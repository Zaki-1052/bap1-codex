# investigations/polycomb/code/fragment_quant.py
"""Measure raw concordant fragments at fixed H2AK119ub windows and positive-control intervals."""
from anchors import *
import argparse,json
import pyarrow.parquet as pq

DEST=RET/'raw_counts'
DEST.mkdir(exist_ok=True)
PRIMARY=['map30','all','unique','short','mono','long','overlap']
SOURCES={'adult':('me3','adult'),'early':('me3','P12'),'ring':('ring','adult'),
        'me1':('k27me1','adult'),'ub':('ub','adult'),'ac':('ac','adult'),'k4':('k4','adult')}
OTHER={'me1':'H3K27me1','ac':'H3K27ac','ub':'H2AK119ub','k4':'H3K4me3'}
def inputs(lab,partial=False):
    src=[]
    if lab=='adult':
        a=read(TAB/'public_me3.tsv')
        for r in a.itertuples():
            path=RET/'fragments'/(r.accession+'.parquet')
            proof=TAB/(r.accession+'_aligned.json')
            if partial and not proof.is_file():continue
            z=json.loads(proof.read_text())
            assert r.label==z['label']
            src.append((r.accession,r.label,r.condition,r.rep,'primary',path,z['hash'],z['autosomes']))
    elif lab in ['early','ring']:
        x=read(TAB/'bam_sources.tsv')
        x=x[x.mark==SOURCES[lab][0]]
        for r in x.itertuples(index=False):
            path=RET/'bam_fragments'/(r.sample+'.parquet')
            proof=TAB/(r.sample+'_BAM.json')
            if partial and not proof.is_file():continue
            z=json.loads(proof.read_text())
            src.append((r.sample,r.sample,r.condition,r.rep,r.role,path,z['product_sha'],z['autosomes']))
    else:
        x=read(R/'investigations/fragments/results/public_metadata.tsv')
        x=x[x.xml_title.str.startswith(OTHER[lab]+'_late_')]
        assert len(x)>0
        for r in x.itertuples():
            path=W/'retained/fragments'/(r.run_accession+'.parquet')
            proof=R/'investigations/fragments/results'/(r.run_accession+'_complete.json')
            if partial and not proof.is_file():continue
            z=json.loads(proof.read_text())
            assert z['label']==r.public_name
            src.append((r.run_accession,z['label'],'ctrl' if r.xml_title.endswith('control') else 'mut',
                        int(r.public_name[-1]),'primary',path,z['sha256'],z['autosomes']))
    if not src:raise ValueError(f'No completed fragment files for {lab}')
    d=pd.DataFrame(src,columns=['key','label','condition','rep','role','path','sha256','expected'])
    assert d.key.is_unique and d.label.is_unique
    if not partial:
        assert d.groupby('condition').size().nunique()==1 and d.condition.nunique()==2
    return d.sort_values(['rep','condition']).reset_index(drop=True)

def windows():
    refs=read(TAB/'late_reference.tsv.gz')
    refs['landmark']='reference_'+refs.index.astype(str)
    u=read_panel(use='all')
    assert u.eligible.all()
    a=read(TAB/'original_me3_ac.tsv.gz')
    a=a[a.clean].copy()
    a['landmark']='legacy_'+a.index.astype(str)
    primary=pd.concat([u[['landmark',*COLUMNS,'center']],refs[['landmark',*COLUMNS,'center']],
                       a[['landmark',*COLUMNS,'center']]],ignore_index=True)
    assert primary.landmark.is_unique and primary.center.gt(0).all()
    primary['wide_clean']=clean(center_window(primary,20001)).clean & ~overlap_mask(center_window(primary,20001),bed(GAPS))
    return primary

def mark_unique(x):
    # The compact files are sorted by chromosome, position, span, MAPQ and orientation.
    # Within a shared endpoint pair the final row has maximum minimum-MAPQ. Keep it once.
    same=(x.left.to_numpy()[1:]==x.left.to_numpy()[:-1]) & (x.span.to_numpy()[1:]==x.span.to_numpy()[:-1])
    return np.r_[~same,True]

def difference(sorted_points,a,b):
    return np.searchsorted(sorted_points,b,'left')-np.searchsorted(sorted_points,a,'left')

def count(start,end,queries,how):
    left=np.sort(start)
    right=np.sort(end)
    mid=np.sort((start+end-1)//2)
    vals={}
    for name,(a,b) in queries.items():
        if how=='overlap':
            y=np.searchsorted(left,b,'left')-np.searchsorted(right,a,'right')
        else:y=difference(mid,a,b)
        assert np.min(y)>=0
        vals[name]=y
    return vals

def measure_file(r,sites):
    out=DEST/(r.key+'.parquet');log=DEST/(r.key+'.json')
    if log.exists():
        meta=json.loads(log.read_text())
        assert meta['source']==r.sha256 and meta['sha256']==hash_file(out)
        assert meta['code']==hash_file(Path(__file__))
        return meta
    assert hash_file(r.path)==r.sha256
    y=pd.read_parquet(r.path,use_threads=False)
    assert len(y)==r.expected
    assert (y.ch.between(1,19)&(y.span>0)).all()
    groups=y.groupby('ch').indices
    slots={};sums={name:0 for name in PRIMARY}
    checked=0;differences=0
    for chrom,idx in sites.groupby('chrom').indices.items():
        z=sites.iloc[idx]
        v=y.iloc[groups[int(chrom[3:])]]
        c=z.center.to_numpy(dtype='i8')
        focus={name:(c-rad,c+rad+1) for name,rad in [('core',200),('near',500),('local',2000),('wide',10000)]}
        focus['body']=(z.start.to_numpy(dtype='i8'),z.end.to_numpy(dtype='i8'))
        a=v.left.to_numpy(dtype='i8');b=a+v.span.to_numpy(dtype='i8')
        assert (np.diff(a)>=0).all()
        align=v.mapq.ge(30).to_numpy()
        size=b-a
        modes={'all':np.ones(len(a),bool),'map30':align,'unique':align&mark_unique(v),
               'short':align&(size<120),'mono':align&(size>=120)&(size<=220),'long':align&(size>220),
               'overlap':align}
        assert np.array_equal(modes['short'].astype(int)+modes['mono']+modes['long'],align.astype(int))
        for name,mask in modes.items():
            sums[name]+=int(mask.sum())
            q=count(a[mask],b[mask],focus,name)
            for window,vals in q.items():
                label=name+'_'+window
                if label not in slots:slots[label]=np.zeros(len(sites),dtype='int32')
                slots[label][idx]=vals
            # Independent direct predicate at two windows per chromosome, verifying off-by-one and counts.
            if name in ('map30','unique','overlap'):
                for j in [len(idx)//3,len(idx)//2]:
                    l,h=c[j]-2000,c[j]+2001
                    if name=='overlap':sizeok=(a<h)&(b>l)
                    else:sizeok=(a+b>=2*l+1)&(a+b<2*h+1)
                    exact=int(np.sum(mask&sizeok))
                    assert exact==q['local'][j],(chrom,name,j,exact,q['local'][j])
                    checked+=1
    assert sums['all']==r.expected
    assert np.array_equal(slots['map30_local'],slots['short_local']+slots['mono_local']+slots['long_local'])
    frame=pd.concat([sites[['landmark']],pd.DataFrame(slots)],axis=1)
    frame.to_parquet(out,index=False,compression='zstd')
    info=dict(key=r.key,label=r.label,source=r.sha256,sha256=hash_file(out),code=hash_file(Path(__file__)),checked=checked,**sums)
    log.write_text(json.dumps(info,indent=2))
    print('checked',r.key,r.label,checked,sums,flush=True)
    return info

def matrix(lab,mode='map30',window='local',partial=False):
    x=inputs(lab,partial)
    tab=[];n=[]
    for r in x.itertuples():
        path=DEST/(r.key+'.parquet')
        meta=json.loads((DEST/(r.key+'.json')).read_text())
        assert hash_file(path)==meta['sha256'] and r.sha256==meta['source']
        n.append(meta[mode])
        cols=[mode+'_'+window] if window!='flank' else [mode+'_wide',mode+'_local']
        u=pd.read_parquet(path,columns=['landmark',*cols],use_threads=False).set_index('landmark')
        if window=='flank':
            if mode=='overlap':raise ValueError("Overlap-mode flank cannot be recovered by subtraction")
            val=u[cols[0]]-u[cols[1]]
        else:val=u[cols[0]]
        assert val.ge(0).all()
        tab.append(val.rename(r.key))
    v=pd.concat(tab,axis=1)
    assert not v.isna().any().any()
    return x.assign(depth=n),v

def run(lab,partial):
    data=inputs(lab,partial)
    sites=windows()
    rows=[measure_file(r,sites) for r in data.itertuples()]
    name=lab+('_partial' if partial else '')
    write(pd.DataFrame(rows),TAB/f'fragment_depth_{name}.tsv')
    mark,stage=SOURCES[lab]
    tnames=tracknames(mark,'ctrl',stage)+tracknames(mark,'mut',stage)
    if not tnames:return
    n=fetch('ub','local',columns=['row',*tnames])
    n['landmark']='ub_'+n.row.astype(str)
    x,values=matrix(lab,partial=partial)
    a=sites.landmark.str.startswith('ub_')
    subset=sites.loc[a,'landmark']
    y=n.set_index('landmark').loc[subset]
    quality=[]
    for j,r in x.iterrows():
        v=values.loc[subset,r.key].to_numpy()
        for k in tnames:
            qc=dict(key=r.key,label=r.label,expected=r.condition,role=r.role,track=k,
                    rho=st.spearmanr(v,y[k]).statistic,
                    log_pearson=st.pearsonr(np.log1p(v),np.log1p(y[k])).statistic)
            quality.append(qc)
    q=pd.DataFrame(quality)
    print(q.sort_values('rho',ascending=False).drop_duplicates('key').round(3).to_string(index=False))
    write(q,TAB/f'fragment_identity_{name}.tsv')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('label',choices=list(SOURCES))
    ap.add_argument('--partial',action='store_true')
    args=ap.parse_args()
    run(args.label,args.partial)
