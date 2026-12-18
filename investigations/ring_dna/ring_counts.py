# investigations/ring_dna/ring_counts.py
"""Independent recount of the main and earlier RING1B libraries at RING1B and H2AK119ub summits."""
import json
from joint import *
sys.path.insert(0,str(R/'investigations/fragments'))
from recount import count_intervals,FILTERS

POLY=R/'investigations/polycomb/results'
F=W/'retained/polycomb'
RAW=KEEP/'ring_reads'
RAW.mkdir(exist_ok=True)


def count(x,r):
    src=F/'bam_fragments'/(r.sample+'.parquet')
    meta=json.loads((POLY/(r.sample+'_BAM.json')).read_text())
    assert r.sample==meta['sample'] and r.role==meta['role'] and r.bam==meta['bam']
    assert hash_file(src)==meta['product_sha']
    a=pd.read_parquet(src,columns=['ch','left','span','mapq'],use_threads=False)
    assert len(a)==meta['autosomes'] and a.mapq.ge(30).sum()==meta['mapq30']
    data=[];depth=[]
    for chrom,i in x.groupby('chrom').indices.items():
        f=a[a.ch.eq(int(chrom[3:]))]
        hits,n=count_intervals(f,x.center.to_numpy()[i],24689+int(chrom[3:]))
        depth.append(n)
        data.append(pd.DataFrame(hits,index=i))
    vals=pd.concat(data).sort_index()
    assert vals.index.equals(x.index)
    vals.insert(0,'id',x.panel+'_'+x.row.astype(str))
    totals=pd.DataFrame(depth).sum()
    assert totals.proper==meta['autosomes'] and totals.q30==meta['mapq30']
    # An independent implementation addressed H2AK119ub but not RING1B summits.
    check=F/'raw_counts'/(r.sample+'.parquet')
    cmeta=json.loads(check.with_suffix('.json').read_text())
    assert cmeta['source']==meta['product_sha'] and cmeta['sha256']==hash_file(check)
    s=pd.read_parquet(check,use_threads=False).set_index('landmark')
    assert s.index.is_unique
    idx=vals.id.isin(s.index)&x.panel.eq('ub')
    n=int(idx.sum())
    assert n>38000,n
    for radius,name in zip([200,500,2000],['core','near','local']):
        for method,previous in [('q30','map30'),('unique','unique'),('proper','all')]:
            assert totals[method]==cmeta[previous]
            np.testing.assert_array_equal(vals.loc[idx,f'{method}_{radius}'],s.loc[vals.id[idx],previous+'_'+name])
    dest=RAW/(r.sample+'.parquet')
    vals.to_parquet(dest,index=False,compression='zstd')
    res=dict(sample=r.sample,role=r.role,rep=r.rep,condition=r.condition,source=cmeta['source'],dest=hash_file(dest),
             n_ub_compared=n,n_verified=n*9,**totals.to_dict())
    print(res,flush=True)
    return res


if __name__=='__main__':
    x=read(TAB/'anchors.tsv.gz')
    rows=read(POLY/'bam_sources.tsv').query("mark=='ring'")
    assert len(rows)==8 and set(rows.role)=={'primary','earlier_batch'}
    res=pd.DataFrame([count(x,r) for r in rows.itertuples()])
    write(res,TAB/'ring_fragments.tsv')
