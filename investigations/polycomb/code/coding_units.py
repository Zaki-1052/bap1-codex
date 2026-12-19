# investigations/polycomb/code/coding_units.py
"""Construct the two gene-body universes and remove ambiguous or masked bases.

RefSeq intervals match the likely Fig. S5 input. GENCODE positions describe
the current annotation. Their counts are alternative analyses of the same
histone libraries. Within the new primary set, no base can support two genes.
"""
from gene_sets_check import BEDTOOLS, StringIO, subprocess, shlex
from anchors import *
from gene_timing import RGENE,ARN
from gene_sets_masks import LOCI
from tempfile import TemporaryDirectory

def subtract(x,bad):
    with TemporaryDirectory(dir=SCRATCH) as tmp:
        a,b=Path(tmp)/'whole.bed',Path(tmp)/'discard.bed'
        x[[*COLUMNS,'id']].sort_values(COLUMNS).to_csv(a,sep='\t',index=False,header=False)
        bad[COLUMNS].sort_values(COLUMNS).to_csv(b,sep='\t',index=False,header=False)
        cmd=list(map(str,[BEDTOOLS,'subtract','-a',a,'-b',b]))
        print(shlex.join(cmd),flush=True)
        raw=subprocess.run(cmd,capture_output=True,text=True,check=True)
        if raw.stderr:print(raw.stderr,flush=True)
        out=read(StringIO(raw.stdout),header=None,names=[*COLUMNS,'id'])
    assert not overlap_mask(out,bad).any() and np.all(out.start<out.end)
    assert np.all(counts(out,out)==1), 'shared output bp'
    left=x.set_index('id').loc[out.id]
    assert np.all(left.start.to_numpy()<=out.start) and np.all(left.end.to_numpy()>=out.end)
    assert np.array_equal(left.chrom,out.chrom)
    assert np.all(counts(out,x)==1), 'ambiguous input gene'
    return out

def overlap_spans(x):
    # Following each edge until the next edge, how many coding genes cover the sequence?
    spans=[]
    for chrom,z in x.groupby('chrom'):
        a=np.r_[z.start.to_numpy(),z.end.to_numpy()]
        w=np.r_[np.ones(len(z),dtype=int),-np.ones(len(z),dtype=int)]
        endpoints,i=np.unique(a,return_inverse=True)
        depth=np.cumsum(np.bincount(i,weights=w))
        assert depth.min()>=0 and depth[-1]==0
        active=depth[:-1]>=2
        spans.append(pd.DataFrame(dict(chrom=chrom,start=endpoints[:-1][active],end=endpoints[1:][active])))
    y=pd.concat(spans,ignore_index=True)
    assert len(y)>0 and (counts(y,x)>=2).all()
    return y

def eligibility(t,z):
    d=t.copy()
    d['gene_bp']=d.end-d.start
    v=z.assign(length=z.end-z.start).groupby('id').agg(retained_bp=('length','sum'),parts=('length','size'))
    d=d.join(v,on='id',validate='1:1')
    for k in ['retained_bp','parts']:d[k]=d[k].fillna(0).astype(int)
    d['fraction']=d.retained_bp/d.gene_bp
    assert d.fraction.between(0,1).all()
    d['eligible']=d.retained_bp.ge(1000)&d.fraction.ge(.5)
    return d

def assignment(g,ref):
    # Identify each gene's largest reciprocal RefSeq coverage, using any coding member only.
    # The 80% threshold requires both intervals to be nearly identical for an archive-status comparison.
    parent=ref[ref.coding_member].reset_index(drop=True)
    i,j=find_overlaps(g,parent).T
    a,b=g.iloc[i],parent.iloc[j]
    overlap=np.minimum(a.end.to_numpy(),b.end.to_numpy())-np.maximum(a.start.to_numpy(),b.start.to_numpy())
    u=overlap/np.maximum(a.gene_bp.to_numpy(),b.gene_bp.to_numpy())
    keep=u>=.80
    assert np.unique(i[keep]).size==keep.sum()
    # Different genes may hit the same union. Drop these mappings as ambiguous where necessary.
    keep &= np.bincount(j[keep],minlength=len(parent))[j]==1
    m=pd.DataFrame(dict(id=g.id.iloc[i[keep]].to_numpy(),ref=parent.id.iloc[j[keep]].to_numpy(),min_overlap=u[keep]))
    cols=['id','reported','encode_v2','Fold','FDR','NR','NM','n_tx']
    m=m.merge(parent[cols].rename(columns={'id':'ref'}),on='ref',validate='1:1')
    return g.merge(m,on='id',how='left',validate='1:1')

def rna_match(g):
    raw=read(RGENE/'gencode_vM10_genes_bed_coordinates.tsv')
    q=raw[raw.biotype.eq('protein_coding')&raw.chrom.isin(AUTO)].copy()
    q=q[~q.gene_id_unversioned.duplicated(False)]
    merged=g.merge(q.rename(columns={'gene_id_unversioned':'ensembl','start':'start10','end':'end10',
                     'gene_id':'id10','gene_symbol':'name10'})[['ensembl','id10','name10','chrom','strand','start10','end10']],
                   on=['ensembl','chrom','strand'],how='left',validate='1:1')
    overlap=(np.minimum(merged.end,merged.end10)-np.maximum(merged.start,merged.start10)).clip(lower=0)
    merged['minimum_reciprocal10']=overlap/np.maximum(merged.gene_bp,merged.end10-merged.start10)
    for k,tag in zip(ARN,['early','adult','interaction'],strict=True):
        data=read(RGENE/f'salmon_joint_adjusted_{k}.tsv').set_index('gene_id')
        y=data.reindex(merged.id10).reset_index()
        for f,new in [('log2FoldChange','lfc'),('lfcSE','se'),('padj','q')]:merged[tag+'_'+new]=y[f]
        if tag=='early':merged['baseMean']=y.baseMean
        else:np.testing.assert_allclose(merged.baseMean,y.baseMean,equal_nan=True)
    merged['paired_rna']=merged[['early_lfc','adult_lfc','interaction_lfc']].notna().all(axis=1)&merged.minimum_reciprocal10.ge(.8)
    merged['expressed']=merged.paired_rna&merged.baseMean.ge(100)
    j=merged.paired_rna
    np.testing.assert_allclose(merged.adult_lfc[j]-merged.early_lfc[j],merged.interaction_lfc[j],atol=1e-6)
    return merged

def main():
    c=read(OUT/'genes.tsv.gz')
    c['id']=c.ensembl
    assert c.id.is_unique and c.chrom.isin(AUTO).all()
    raw=read(TAB/'h3k27me1_status.tsv.gz')
    r=raw[raw.auto].copy().reset_index(drop=True)
    r['id']='Ref_'+r.index.astype(str)
    assert r.id.is_unique and len(r)==21342
    black=pd.concat([*blacklists().values(),bed(GAPS)],ignore_index=True)
    black=black[black.chrom.isin(AUTO)]
    overlap=overlap_spans(c)
    gr=subtract(r,black)
    gc=subtract(c,pd.concat([black,overlap],ignore_index=True))
    r=eligibility(r,gr)
    c=eligibility(c,gc)
    c['intact']=c.fraction.eq(1)
    c=rna_match(assignment(c,r))
    h=read(TAB/'gene_location_sites.tsv.gz')
    ids=h[h.promoter_ok&h.interior_ok].ensembl
    c['in_701']=c.ensembl.isin(ids)
    assert c.in_701.sum()==701
    # Reconstruct both plausible numerical conventions in the original comparison.
    # The per-base masked version uses BED positions, as does GENCODE.
    full=r[r.reported][[*COLUMNS,'id']]
    source=pd.concat([gc.assign(scope='coding'),gr.assign(scope='ref_clean'),full.assign(scope='ref_raw'),
                      full.assign(scope='ref_width',start=full.start-1)],ignore_index=True)
    assert source.start.ge(0).all() and source.end.le(source.chrom.map(LENGTHS)).all()
    assert not source.duplicated(['id','scope',*COLUMNS]).any()
    expected=r.set_index('id').loc[full.id,'width']
    np.testing.assert_array_equal((full.end-full.start+1).to_numpy(),expected.to_numpy())
    write(c,TAB/'coding_genes.tsv.gz')
    write(r,TAB/'coding_references.tsv.gz')
    write(source,TAB/'coding_segments.tsv.gz')
    write(overlap,TAB/'coding_overlaps.tsv.gz')
    print('status',source.groupby('scope').id.agg(['size','nunique']).to_string(),flush=True)
    print('all coding',len(c),'eligible',c.eligible.sum(),'with RNA',(c.eligible&c.paired_rna).sum(),
          'expressed',(c.eligible&c.expressed).sum(),'in 701',(c.in_701&c.eligible).sum())
    print(c[c.name.isin(LOCI)][['name','gene_bp','retained_bp','fraction','ref','reported','eligible','in_701','expressed','adult_lfc']].to_string(index=False))
if __name__=='__main__':main()
