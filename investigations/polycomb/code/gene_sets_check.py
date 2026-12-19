# investigations/polycomb/code/gene_sets_check.py
"""Check merged transcript coordinates with BEDTools. Count coding units and ambiguous assignments."""
from gene_sets import *
from io import StringIO
import shlex

BEDTOOLS=Path(os.environ['MARINER'])/'bin/bedtools'

def verified_table():
    q=source(SOURCES['curated'])
    raw=read(SOURCES['curated'],header=None)
    assert q.transcript.equals(raw[3]) and q.start.equals(raw[1])
    # RefSeq NR records have no coding segment in this UCSC table.
    assert q.prefix.eq('NR').equals(raw[6].eq(raw[7]))
    assert raw[6].ge(q.start).all() and raw[7].le(q.end).all()
    union=components(q,-1)
    bed=raw[[0,1,2,3,5,6,7]].sort_values([0,1,2])
    assert np.array_equal(bed.index.sort_values(),raw.index)
    # Use a coordinate-only BED3 stream with a simple, independent coding indicator in col4.
    bed=bed.iloc[:,:3].assign(nonempty=(~q.prefix.eq('NR')).astype(int))
    print(subprocess.run([BEDTOOLS,'--version'],capture_output=True,check=True).stdout.decode(),flush=True)
    cmd=list(map(str,[BEDTOOLS,'merge','-i','-','-d','-1','-c','4,4','-o','count,sum']))
    print(shlex.join(cmd),flush=True)
    output=subprocess.run(cmd,input=bed.to_csv(sep='\t',header=False,index=False),capture_output=True,text=True,check=True)
    expected=read(StringIO(output.stdout),header=None,names=[*COLUMNS,'num','coding'])
    pd.testing.assert_frame_equal(union[COLUMNS],expected[COLUMNS])
    np.testing.assert_array_equal(union.n_tx,expected.num)
    np.testing.assert_array_equal(union.NM+union.NP,expected.coding)
    print('BEDTools exact intervals',len(union),flush=True)
    x=labels(PATH['v2'])
    x['dpa_rank']=np.arange(1,len(x)+1)
    y=union.merge(x,on=COLUMNS,how='left',validate='1:1')
    assert y.dpa_rank.notna().sum()==len(x)
    y['tested']=y.dpa_rank.notna()
    y['up']=y.up.eq(True); y['down']=y.down.eq(True)
    y['coding_member']=~y.nr_only
    y['nr_only_test']=y.nr_only&y.tested
    return y

def annotate(a,g,label):
    # Check both raw BED convention and one extra base at left, suggested by inclusive DiffBind width.
    assert a.chrom.isin(AUTO).all() and g.chrom.isin(AUTO).all()
    reg=a[COLUMNS]
    i,j=find_overlaps(reg,g).T
    count=np.bincount(i,minlength=len(reg))
    n=counts(reg.assign(start=reg.start-1),g)
    a[label+'_overlap']=count
    a[label+'_end_shift']=n-count
    a[label+'_none']=count==0
    a[label+'_one']=count==1
    a[label+'_multi']=count>=2
    assert n.min()>=0 and np.all(n>=count)
    mapping=pd.DataFrame(dict(index=i,gene=g.name.to_numpy()[j],ensembl=g.ensembl.to_numpy()[j]))
    z=mapping.groupby('index')
    a[label+'_gene']=z.gene.agg(','.join)
    a[label+'_id']=z.ensembl.agg(','.join)
    out=np.minimum(reg.end.to_numpy()[i],g.end.to_numpy()[j])-np.maximum(reg.start.to_numpy()[i],g.start.to_numpy()[j])
    w=(reg.end-reg.start).to_numpy()[i]
    t=(g.end-g.start).to_numpy()[j]
    assert (out>0).all() and (out<=np.minimum(w,t)).all()
    f=np.minimum(out/w,out/t)
    indexed=g.ensembl.to_numpy()[j]
    a[label+'_reciprocal_max']=pd.Series(f).groupby(i).max().reindex(reg.index).fillna(0)
    a[label+'_unambiguous']=(a[label+'_reciprocal_max']>=.8)&a[label+'_one']
    return a

def main():
    y=verified_table()
    write(y,TAB/'h3k27me1_intervals.tsv.gz')
    q=y[y.tested&y.chrom.isin(AUTO)].reset_index(drop=True)
    g=read(OUT/'genes.tsv.gz')
    q=annotate(q,g,'M25')
    v=read(R/'investigations/rna/tables/gencode_vM10_genes_bed_coordinates.tsv')
    v=v[v.biotype.eq('protein_coding')&v.chrom.isin(AUTO)].rename(columns={'gene_symbol':'name','gene_id_unversioned':'ensembl'})
    q=annotate(q,v.reset_index(drop=True),'M10')
    q['neither_annotation']=q.M10_none&q.M25_none
    q['nr_neither_annotation']=q.nr_only&q.neither_annotation
    q['both_unique']=q.M10_unambiguous&q.M25_unambiguous&q.M10_id.eq(q.M25_id)
    q['both_multi']=q.M10_multi&q.M25_multi
    q['unshared']=counts(q,q).astype(int)==1
    assert q.unshared.all()
    z=clean(q)
    write(z,TAB/'h3k27me1_autosomes.tsv.gz')
    records=[]
    for label,x in [('eligible_transcript_unions',y),('untested',y[~y.tested]),
                    ('figS5',y[y.tested&y.chrom.ne('chrM')]),('autosomes',z),('clean',z[z.clean])]:
        flags=['nr_only','coding_member','mixed_NM_NR','multi_tx','two_strands']
        if 'M25_none' in x:
            flags.extend([k for k in x.columns if re.fullmatch(r'M(10|25)_(none|one|multi|unambiguous|end_shift)',k)])
            flags+=['neither_annotation','nr_neither_annotation','both_unique','both_multi']
        for f in flags:
            use=x[f].gt(0)
            records.append(dict(pop=label,attribute=f,n=len(x),n_with=use.sum(),n_other=(~use).sum(),up=x.up.sum(),down=x.down.sum(),
                                up_with=x.up[use].sum(),down_with=x.down[use].sum(),up_other=x.up[~use].sum(),down_other=x.down[~use].sum()))
    out=pd.DataFrame(records)
    print(out[out['pop'].isin(['figS5','autosomes'])].to_string(index=False))
    write(out,TAB/'h3k27me1_interpretation.tsv')
    for gene in ['Reck','Plxnb1','Elovl2','Lsamp','Zbtb20','Rims1','Mctp1','Syt1']:
        use=z.M25_gene.fillna('').map(lambda x:gene in x.split(','))
        print(gene,z.loc[use,[*COLUMNS,'M25_gene','M10_gene','Fold','FDR']].to_string(index=False),flush=True)
if __name__=='__main__':main()
