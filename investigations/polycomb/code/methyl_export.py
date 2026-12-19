# investigations/polycomb/code/methyl_export.py
"""Freeze the exact 4,752-row input to methyl_disjoint.nominate for independent reweighting."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from helpers import TAB,hash_file,read,write
from methyl_disjoint import ARM,COMMON,source,nominate
from me1_forecast import panels,signals
from cross_design import balance
from k36split import k36matrix

OUT=TAB/'rebalance'
GROUPS=['ctrl','mut']


def export():
    OUT.mkdir(exist_ok=True)
    d,m,k,follow=source('main')
    keys=read(TAB/'methyl_keys_main.tsv')
    assert len(d)==4752 and d.landmark.is_unique and d.columns.is_unique
    assert d.landmark.equals(keys.landmark) and d.chrom.equals(keys.chrom) and d.center.equals(keys.center)
    assert np.all(d.baseline_k==0) and np.isfinite(d[COMMON].to_numpy(dtype='f8')).all()
    assert d.historic_gain.dropna().isin([True,False]).all()
    # This is the sole mixed-type column. Keep null as null in Parquet.
    d['historic_gain']=d.historic_gain.astype('boolean')
    arrays={'landmark':d.landmark.to_numpy(dtype=str),'chrom':d.chrom.to_numpy(dtype=str),
            'center':d.center.to_numpy(dtype='i8'),'m':m,'k':k,'k36me3':k36matrix(d,'k36me3')}
    y,labels=panels(d,'map30')
    rows=[]
    for tag in ['me1','early','adult','ac']:
        info,n,v=signals(d,tag,'map30')
        assert info.condition.to_list()==['ctrl']*(len(info)//2)+['mut']*(len(info)//2)
        assert info.rep.to_list()==list(range(1,len(info)//2+1))*2
        if tag in y:
            np.testing.assert_array_equal(y[tag],v)
            assert labels[tag].key.equals(info.key)
        if tag=='me1':
            np.testing.assert_array_equal(m,np.log2(v+.25).reshape(m.shape))
        for name,values in [('counts',n),('cpm',v),('log',np.log2(.25+v))]:
            arrays[tag+'_'+name]=np.asarray(values).reshape(len(d),2,-1)
        for j,row in info.iterrows():
            rows.append(dict(assay=tag,key=row.key,condition=row.condition,rep=row.rep,
                   age=row.age,sex=row.sex,collection=row.collection,source_sha=row.sha256))
    sheet=read(TAB/'k36_metadata.tsv')
    for mark,array in [('H3K36me2','k'),('H3K36me3','k36me3')]:
        chosen=sheet[sheet.mark==mark].sort_values(['condition','rep']).reset_index(drop=True)
        assert chosen.condition.tolist()==['ctrl']*6+['mut']*6 and chosen.rep.tolist()==[1,2,3,4,5,6]*2
        assert arrays[array].shape==(len(d),2,6)
        for row in chosen.itertuples(index=False):
            rows.append(dict(assay=array,key=row.track,condition=row.condition,rep=row.rep,
               sex=row.sex,animal_tag=row.tag,birth_YYMMDD=row.birth_YYMMDD,file=row.plot))
    meta=pd.DataFrame(rows)
    meta['group_index']=meta.condition.map({'ctrl':0,'mut':1})
    meta['sample_index']=meta.rep-1
    write(meta,OUT/'libraries.tsv')
    write(keys,OUT/'keys.tsv')
    d.to_parquet(OUT/'d.parquet',compression='zstd',index=False)
    follow.to_parquet(OUT/'follow.parquet',compression='zstd',index=False)
    np.savez_compressed(OUT/'arrays.npz',**arrays)
    # All fields, data types and axes must survive the round trip, including
    # the keys used by the separate DNA analysis.
    q=pd.read_parquet(OUT/'d.parquet',use_threads=False)
    back=pd.read_parquet(OUT/'follow.parquet',use_threads=False)
    pd.testing.assert_frame_equal(q,d,check_exact=True)
    pd.testing.assert_frame_equal(back,follow,check_exact=True)
    with np.load(OUT/'arrays.npz',allow_pickle=False) as store:
        for name,observed in arrays.items():
            np.testing.assert_array_equal(observed,store[name])
        mm=store['m'];kk=store['k']
    orig=read(TAB/'methyl_disjoint_main_assignments.tsv.gz')
    baseline=orig[['split','fold','choose_m','baseline_m_id','verify_m','choose_k','baseline_k_ids','verify_k',
                   'threshold_m','threshold_k']].drop_duplicates().sort_values(['split','fold'])
    assert len(baseline)==288
    write(baseline,OUT/'rotations.tsv')
    verified=[]
    for x,g,part in nominate(q,mm,kk,back,'main'):
        r=orig[orig.split.eq(part['split'])&orig.fold.eq(part['fold'])].set_index('group').loc[ARM]
        np.testing.assert_array_equal(r.n,np.bincount(g,minlength=4))
        for field,value in part.items():
            if field.startswith('threshold'):
                np.testing.assert_allclose(r[field],value,atol=1.e-12)
            else:
                assert r[field].eq(value).all()
        if part['fold']==0:
            result=balance(x,g,common=[*COMMON,'baseline_m'],within_u=['selected_m','selected_m_sq'],
                           within_k=['selected_k','selected_k_sq'],min_ess=40.)
            fields=['selected_m','selected_k','checked_m','checked_k','baseline_m','baseline_k','ub_d','ac_d']
            np.testing.assert_allclose(result.weights.T@x[fields].to_numpy(),r[fields].to_numpy(),atol=1.e-8)
        verified.append(part)
    assert len(verified)==288
    print('Passed round trip',d.shape,'arrays',[(k,v.shape) for k,v in arrays.items()])
    print('Verified all 288 original assignments and the first full entropy fit for each of eight M rotations.')
    spec=dict(n=len(d),columns=list(d),common=COMMON+['baseline_m'],within_u=['selected_m','selected_m_sq'],
              within_k=['selected_k','selected_k_sq'],group_order=GROUPS,arms=ARM,
              axes='site, genotype (0 control, 1 mutant), sample (zero based)',
              m='H3K27me1 log2(CPM + 0.25)',k='H3K36me2 log2(1 + plotting signal), including pair 4',
              k36me3='H3K36me3 log2(1 + plotting signal)',
              exposure='d.baseline_k is a placeholder. nominate sets it anew in every fold.',
              comparison='early and adult H3K27me3 map30 proper autosomal midpoint counts and CPM, log2(CPM + 0.25)',
              software=hash_file(Path(__file__)),verified=288)
    (OUT/'meta.json').write_text(json.dumps(spec,indent=2)+'\n')
    write(pd.DataFrame([dict(name=f.name,bytes=f.stat().st_size,sha256=hash_file(f)) for f in sorted(OUT.iterdir())
       if f.name in ['meta.json','d.parquet','follow.parquet','arrays.npz','keys.tsv','libraries.tsv','rotations.tsv']]),OUT/'inventory.tsv')


if __name__=='__main__':
    export()

