# investigations/regulatory_dna/split_markers.py
"""Independent chromatin collection nominations, before examining held-out changes."""
from screen import *
import readouts
import sys
from collections import defaultdict

SOURCE=ac.KEEP/'tiles'
ASSAYS=['k4','ring','ac','atac']
GROUPS=['small','large']
INFO=ac.TAB/'counts_base.tsv'
SPLIT=KEEP/'collections'


def samples():
    m=readouts.libraries('base').copy()
    m=m[m.included&m.mark.isin([*ASSAYS,'ring_extra'])].copy()
    m['assigned']=m.mark.replace({'ring_extra':'ring'})
    # The single earlier RING pair is held separate from the primary series.
    m['half']=np.where(m['mark'].eq('ring_extra'),'small','large')
    for mark in ['k4','ac','atac']:
        selected=m.mark==mark
        earliest=m.loc[selected,'collection'].min()
        m.loc[selected&(m.collection==earliest),'half']='small'
    split=m.groupby(['assigned','half','gt']).size().unstack()
    print(split)
    assert (split.ctrl==split.mut).all()
    assert all(split.at[(a,'small'),'ctrl']==1 for a in ASSAYS[:3])
    assert [split.at[(a,'large'),'mut'] for a in ASSAYS]==[2,3,4,3]
    assert split.at[('atac','small'),'mut']==3
    return m.reset_index(drop=True)


def extract(c,m):
    # Recover the exact pooled counts within each collection. The previous
    # summaries retain direction but only report the pooled depth overall.
    original=SOURCE/(c+'_base.parquet')
    qc=read(ac.TAB/'profiles_base.tsv').set_index('chrom').loc[c]
    assert hash_file(original)==qc.sha256
    names=['chrom','start']+[k+'_'+s for k in [*ASSAYS,'ring_extra'] for s in ['d','c','pool','d0']]
    panel=pd.read_parquet(original,columns=names,use_threads=False)
    result=panel[['chrom','start']].copy()
    raw=np.stack([readouts.genomic_counts(c,panel.start.values,row,['unique'])[:,1,0] for row in m.itertuples()],axis=1)
    assert raw.min()>=0
    mut=m['gt'].eq('mut').to_numpy()
    scaled=raw*(1.e6/m['unique'].values)
    for mark in ASSAYS:
        main=m.mark.eq(mark).to_numpy()
        d,base,_=readouts.cmp(scaled[:,main],mut[main])
        np.testing.assert_allclose(d,panel[mark+'_d'],rtol=5.e-6,atol=1.e-6)
        np.testing.assert_allclose(base,panel[mark+'_c'],rtol=5.e-6,atol=1.e-6)
        np.testing.assert_array_equal(raw[:,main].sum(1),panel[mark+'_pool'])
        for half in GROUPS:
            use=(m.assigned.eq(mark)&m.half.eq(half)).values
            prefix=mark+'_'+half
            d,base,separation=readouts.cmp(scaled[:,use],mut[use])
            result[prefix]=d.astype('f4')
            result[prefix+'_base']=base.astype('f4')
            result[prefix+'_pool']=raw[:,use].sum(1,dtype='i4')
            if half=='small' or mark=='ring':
                k=('ring_extra_d' if half=='small' else 'ring_d') if mark=='ring' else mark+'_d0'
                np.testing.assert_allclose(d,panel[k],rtol=5.e-6,atol=1.e-6)
        result[mark+'_d']=panel[mark+'_d']
        result[mark+'_pool']=panel[mark+'_pool']
    return result


def main():
    SPLIT.mkdir(exist_ok=True)
    m=samples()
    inputs=[]
    for r in m.itertuples():
        src=readouts.DEST/r.filename
        assert hash_file(src)==r.sha256
        inputs.append((r.sample,r.sha256,r.half))
    write(m,TAB/'collection_samples.tsv')
    manifest=dict(inputs=inputs,readouts=hash_file(Path(readouts.__file__)),script=hash_file(Path(__file__)),
                 counts=hash_file(INFO),base=hash_file(ac.TAB/'profiles_base.tsv'))
    identity=hashlib.sha256(json.dumps(manifest).encode()).hexdigest()
    records=[]
    for c in AUTO:
        f=SPLIT/(c+'.parquet')
        info=f.with_suffix('.json')
        if info.exists():
            rec=json.loads(info.read_text())
            assert rec['basis']==identity and hash_file(f)==rec['sha256']
        else:
            panel=extract(c,m)
            panel.to_parquet(f,compression='zstd',index=False)
            pd.testing.assert_frame_equal(pd.read_parquet(f,use_threads=False),panel)
            rec=dict(chrom=c,n=len(panel),sha256=hash_file(f),bytes=f.stat().st_size,basis=identity)
            info.write_text(json.dumps(rec))
        print(c,rec['n'],flush=True)
        records.append(rec)
    write(pd.DataFrame(records),TAB/'collection_sources.tsv')


if __name__=='__main__':main()
