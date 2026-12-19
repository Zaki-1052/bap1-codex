# investigations/direction/select_targets.py
"""A fixed subset of the common CpGs for an optional, small Expanse measurement."""
import gzip
from panel import *

EM=HERE/'external_check'
SEED=548109
CONTROLS=R/'investigations/assay_qc/em_inputs.tsv'


def control_hash(f):
    # Checksum only of sorted, normalized counts that also occur in Zara's
    # eight positive-control exports. A source with no control will be flagged.
    q=read(f,keep_default_na=False)
    assert list(q)==['chrBase','chr','base','strand','coverage','freqC','freqT']
    assert q.chr.eq('plasmid_puc19c').all() and q.strand.isin(['F','R']).all()
    assert len(q)==346 and q.base.is_unique
    vals=[(int(r.base),r.strand,int(r.coverage),int(round(100*r.freqC))) for r in q.itertuples()]
    return hashlib.sha256(json.dumps(sorted(vals),separators=(',',':')).encode()).hexdigest()


def choose():
    meta=read(R/'investigations/cohorts/results/deep_EM_evoC.tsv')
    controls=read(CONTROLS)
    labels=[]
    for a in controls.itertuples():
        f=P/'new/puc19_cpg'/Path(a.path).name
        assert hash_file(f)==a.sha256
        sample=meta[meta.em_sample==a.sample]
        assert len(sample)==3
        label=sample.library.unique().item()
        assert label.endswith(f.name.removesuffix('_pUC19_CpG.tsv'))
        labels.append(dict(sample=a.sample,prefix=label,plasmid=control_hash(f)))
    assert len(labels)==8 and len({v['plasmid'] for v in labels})==8
    frames=pop.regions()
    rng=np.random.default_rng(SEED)
    items=[]
    for c in AUTO:
        x,m,pos,sub,g,code,shift,_=pop.prepare(c,frames)
        # Both sampling masks are generated on the same full eligible grid.
        # Never assign on a mutant signal, a strand preference or coverage
        # in an unavailable external series.
        eligible=np.any(np.stack([m[name,k] for k in ORDER for name in ['gain','loss']]),axis=0)
        z=rng.random((len(g),2))
        lineage=eligible[g]&(z[:,0]<.15)
        background=z[:,1]<.005
        ix=np.flatnonzero(lineage|background)
        b=g[ix]
        data=dict(chrom=c,pos0=pos[sub[ix]],start=x.start.to_numpy()[b],code=code[ix],shift=shift[ix],
                  tail=lineage[ix],background=background[ix])
        for nm in ['gain','loss','stable','gain_ac_loss','loss_ac_loss','gain_both','gain_neither']:
            for k in ORDER:data[nm+k]=m[nm,k][b]
        items.append(pd.DataFrame(data))
        print(c,len(ix),int(lineage.sum()),int(background.sum()),flush=True)
    target=pd.concat(items,ignore_index=True)
    file=TAB/'em_panel.parquet'
    target.to_parquet(file,compression='zstd',index=False)
    assert pd.read_parquet(file,use_threads=False).equals(target)
    x=target[['chrom','pos0']].rename(columns={'pos0':'base'})
    x['base']+=1
    assert not x.duplicated().any()
    out=EM/'sites.tsv.gz'
    with out.open('wb') as stream:
        with gzip.GzipFile(filename='',mode='wb',fileobj=stream,mtime=0) as data:
            data.write(x.to_csv(index=False,sep='\t').encode('ascii'))
    assert np.array_equal(read(out).values,x.values)
    manifest=dict(assembly='mm10',sites=len(x),sha256=hash_file(out),libraries=labels)
    (EM/'panel.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('selected',len(target),'discovery',int(target['tail'].sum()),'all',int(target.background.sum()),
          'hashes',hash_file(file),hash_file(out),flush=True)


if __name__=='__main__':choose()
