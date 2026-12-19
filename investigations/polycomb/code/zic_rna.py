# investigations/polycomb/code/zic_rna.py
"""Distinguish stranded RNA across gene bodies, annotated exons and splice junctions at the Zic locus."""
from collections import defaultdict,Counter
import importlib.metadata as versions
import pysam,re
import statsmodels.api as sm
from helpers import *

RDIR=R/'investigations/rna/tables'
PATH=L/'rnaseq/mouse'
GTF=PATH/'gencode.vM10.annotation.gtf'
NAMES=['Zic1','Zic4','Gm29478','Gm28703','Gm28652','Gm31409']
CONTROL=['Eomes']
CANDIDATES=NAMES+CONTROL
# GENCODE vM10 calls ENSMUSG00000109896.1 RP24-90N20.1. vM25 uses Gm31409.
ALIAS={'RP24-90N20.1':'Gm31409'}
LO,HI=90200000,92100000
STEP=1000
def annotation():
    genes=read(RDIR/'gencode_vM10_genes_bed_coordinates.tsv')
    genes['gene_symbol']=genes.gene_symbol.replace(ALIAS)
    g=genes[genes.gene_symbol.isin(CANDIDATES)].copy()
    assert len(g)==len(CANDIDATES) and g.gene_symbol.is_unique
    q=read(TAB/'zic_region_genes.tsv').set_index('name',verify_integrity=True)
    for u in g.itertuples(index=False):
        if u.gene_symbol in CONTROL:continue
        a=q.loc[u.gene_symbol]
        assert (u.start,u.end,u.strand,u.gene_id)==(a.start,a.end,a.strand,a.gene_id)
    tr=defaultdict(list)
    rows=[]
    with GTF.open() as h:
        for line in h:
            if line.startswith('#'):continue
            fields=line.split('\t')
            if fields[2]!='exon':continue
            if not any(('gene_name "'+n+'"') in fields[8] for n in [*CANDIDATES,*ALIAS]):continue
            a=dict(re.findall(r'([A-Za-z_]+) "([^"]+)"',fields[8]))
            x=ALIAS.get(a['gene_name'],a['gene_name'])
            t=a['transcript_id']
            l,r=int(fields[3])-1,int(fields[4])
            tr[(x,t)].append((l,r))
            rows.append([x,t,fields[0],l,r,fields[6]])
    exons=defaultdict(set)
    junctions=defaultdict(set)
    for (gene,transcript),r in tr.items():
        x=sorted(set(r))
        exons[gene].update(x)
        for a,b in zip(x,x[1:]):
            assert a[1]<b[0]
            junctions[gene].add((a[1],b[0]))
    for u in g.itertuples(index=False):
        v=sorted(exons[u.gene_symbol])
        assert v and min(a for a,b in v)==u.start and max(b for a,b in v)==u.end
        print(u.gene_symbol, u.gene_id,len(v),'exons',len(junctions[u.gene_symbol]),'junctions')
    write(pd.DataFrame(rows,columns=['gene','transcript','chrom','start','end','strand']),TAB/'zic_rna_exons.tsv')
    return genes,g,exons,junctions

def source_strand(r):
    # R1 is antisense in the ISR libraries. Invert that strand for R1 only.
    return '+' if r.is_read1==r.is_reverse else '-'

def collect(bam,chrom,lo,hi):
    # Count fragment identities, collapsing read pairs. Exclude multi-alignments, unmapped reads
    # and technical failures as in the RNA investigation's gene-body analysis.
    reads=defaultdict(list)
    junctions=defaultdict(set)
    for r in bam.fetch(chrom,lo,hi):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_qcfail:continue
        if r.is_read1==r.is_read2:continue
        assert r.has_tag("NH")
        if r.get_tag("NH")!=1:continue
        key=(r.query_name,source_strand(r))
        reads[key].extend(r.get_blocks())
        if not any(k==3 for k,n in r.cigartuples):continue
        pos=r.reference_start
        for k,n in r.cigartuples:
            if k==3:junctions[key].add((pos,pos+n))
            if k in [0,2,3,7,8]:pos+=n
        assert pos==r.reference_end
    return reads,junctions

def profile(bam):
    reads,_=collect(bam,'chr9',LO,HI)
    # A fragment contributes once to every tile with an aligned base, never across a splice gap.
    out=np.zeros(((HI-LO)//STEP,2),dtype=np.int32)
    for (key,strand),blocks in reads.items():
        items=set()
        for l,r in blocks:
            if l>=HI or r<=LO:continue
            items.update(range((max(LO,l)-LO)//STEP,1+(min(HI,r)-LO-1)//STEP))
        if items:
            out[list(items),int(strand=='-')]+=1
    z=pd.DataFrame(dict(start=np.arange(LO,HI,STEP),plus=out[:,0],minus=out[:,1]))
    z['end']=z.start+STEP
    return z

def hits(blocks,ranges):return any(l<d and a<r for l,r in blocks for a,d in ranges)

def gene_counts(bam,genes,row,exons,known_junctions):
    chrom,l,h,name,s=row.chrom,row.start,row.end,row.gene_symbol,row.strand
    same=genes[(genes.chrom==chrom)&(genes.start<h)&(genes.end>l)&genes.gene_id.ne(row.gene_id)&genes.strand.eq(s)]
    opposite=genes[(genes.chrom==chrom)&(genes.start<h)&(genes.end>l)&genes.strand.ne(s)]
    shared=list(zip(same.start,same.end))
    opp=list(zip(opposite.start,opposite.end))
    reads,junctions=collect(bam,chrom,l,h)
    counts=Counter()
    splice=Counter()
    for key,blocks in reads.items():
        if not hits(blocks,[(l,h)]):continue
        strand=key[1]
        if strand!=s:
            counts['opposite']+=1
            continue
        if hits(blocks,shared):continue
        counts['body']+=1
        exon=hits(blocks,exons)
        counts['exon' if exon else 'intron']+=1
        if not hits(blocks,opp):
            counts['clear_body']+=1
            if exon:counts['clear_exon']+=1
        js=junctions.get(key,set())
        if js:
            counts['spliced']+=1
            if js & known_junctions:counts['annotated_splice']+=1
            splice.update(js)
        pos=row.start if s=='+' else row.end-1
        for a,b,tag in [(0,2000,'first2kb'),(2000,10000,'next8kb'),(10000,10**9,'after10kb')]:
            window=(max(pos+a,l),min(pos+b,h)) if s=='+' else (max(pos+1-b,l),min(pos+1-a,h))
            if window[1]>window[0] and hits(blocks,[window]):counts[tag]+=1
    assert counts['body']==counts['exon']+counts['intron']
    return counts,splice

ENDPOINTS=['body','clear_body','exon','clear_exon','intron','spliced','annotated_splice','opposite','first2kb','next8kb','after10kb']
def quantify():
    genes,g,exons,junctions=annotation()
    print('versions',[(n,versions.version(n)) for n in ['pandas','pysam','numpy','statsmodels']])
    s=read(RDIR/'public_rnaseq_biology.tsv').query("stage=='adult'").rename(columns={'public_name':'sample'})
    a=read(RDIR/'adult_original_alignment_qc.tsv').rename(columns={'public_name':'sample'})
    sf=read(RDIR/'adult_te_size_factors.tsv')
    s=s.merge(a[['sample','accession','condition','STAR_unique_pairs']],validate='one_to_one')
    s=s.merge(sf.assign(condition=sf.condition.str.lower()),validate='one_to_one')
    assert len(s)==14 and s.groupby('condition').size().eq(7).all()
    s['depth_sf']=s.STAR_unique_pairs/st.gmean(s.STAR_unique_pairs)
    s['stratum']=s[['age_days','sex','birth_date','collection_date']].astype(str).agg('_'.join,axis=1)
    t=s.groupby(['stratum','condition']).size().unstack()
    print(t); assert t.ctrl.eq(t.mut).all() and len(t)==5
    rows=[];links=[];bins=[]
    print('annotation',GTF,hash_file(GTF))
    for sample in s.itertuples(index=False):
        name=sample.sample
        p=PATH/'aligned'/f'{name}_Aligned.sortedByCoord.out.bam'
        print(name,p,p.stat().st_size,hash_file(Path(str(p)+'.bai')))
        with pysam.AlignmentFile(p,'rb') as bam:
            assert bam.get_reference_length('chr9')==LENGTHS['chr9']
            bins.append(profile(bam).assign(sample=name))
            for q in g.itertuples(index=False):
                gene=q.gene_symbol
                k,j=gene_counts(bam,genes,q,exons[gene],junctions[gene])
                rows.append([name,gene,*[k[e] for e in ENDPOINTS]])
                for (u,v),n in j.items():
                    links.append([name,gene,q.chrom,u,v,q.strand,n,(u,v) in junctions[gene]])
    counts=pd.DataFrame(rows,columns=['sample','gene',*ENDPOINTS])
    # Ascertain agreement with an independent same-input implementation.
    ref=read(RDIR/'adult_targeted_gene_body_counts.tsv')
    x=ref[ref.gene_symbol.eq('Eomes')].set_index('sample')
    y=counts[counts.gene.eq('Eomes')].set_index('sample').loc[x.index]
    assert len(y)==len(x)==14
    for old,new in [('n_fragments_gene_body','body'),('n_exon_any_fragments','exon'),('n_intronic_only_fragments','intron'),('n_spliced_fragments','spliced')]:
        np.testing.assert_array_equal(x[old],y[new])
    print('Eomes counts match other implementation in 14 libraries')
    write(pd.DataFrame(links,columns=['sample','gene','chrom','intron_start','intron_end','strand','n','annotated']),TAB/'zic_rna_splice.tsv')
    write(pd.concat(bins,ignore_index=True),TAB/'zic_rna_tiles.tsv.gz')
    write(counts,TAB/'zic_rna_counts.tsv')
    write(s,TAB/'zic_rna_libraries.tsv')

def estimates():
    s=read(TAB/'zic_rna_libraries.tsv')
    d=read(TAB/'zic_rna_counts.tsv')
    q=d.merge(s, on='sample',validate='many_to_one')
    rows=[]
    for gene,a in q.groupby('gene'):
        x=pd.get_dummies(a.stratum,dtype='float64')
        x['genotype']=a.condition.eq('mut').astype(float)
        assert np.linalg.matrix_rank(x)==x.shape[1]==6
        for event in ENDPOINTS:
            n=a[event]
            for scale in ['size_factor','depth_sf']:
                y=n/a[scale]
                start,stop=y.groupby(a.condition).mean().loc[['ctrl','mut']]
                det_ctrl,det_mut=n.gt(0).groupby(a.condition).sum().loc[['ctrl','mut']]
                beta=low=high=np.nan
                if n.mean()>=5:
                    model=sm.OLS(np.log2(y+.5),x).fit()
                    assert model.df_resid==8
                    beta=model.params.genotype
                    low,high=model.conf_int().loc['genotype']
                rows.append([gene,event,scale,n.mean(),start,stop,det_ctrl,det_mut,beta,low,high])
    z=pd.DataFrame(rows,columns=['gene','region','scale','raw_mean','ctrl_mean','mut_mean','n_control_positive','n_mut_positive','effect','low','high'])
    write(z,TAB/'zic_rna_effects.tsv')
    print(z.query("scale=='size_factor' and region in ['body','clear_body','exon','intron','annotated_splice']").round(3).to_string(index=False))

def legacy():
    tables=['p12_early_modality_genes','adult_genes','p12_early_modality_recovered_joint_genotype_age_interaction','adult_te_age_sex_adjusted_genes','salmon_p12_original_only_adjusted_genes','salmon_p12_no_largest_adjusted_genes']
    rows=[];cols=['gene_symbol','baseMean','log2FoldChange','lfcSE','pvalue','padj','ci95_low_log2','ci95_high_log2']
    for nm in tables:
        p=RDIR/(nm+'.tsv')
        d=read(p)
        print(nm,hash_file(p))
        d['gene_symbol']=d.gene_symbol.replace(ALIAS)
        z=d[d.gene_symbol.isin(NAMES)]
        assert z.gene_symbol.is_unique
        rows.append(z[cols].set_index('gene_symbol').reindex(NAMES).reset_index().assign(source=nm))
    write(pd.concat(rows,ignore_index=True),TAB/'zic_rna_other.tsv')

if __name__=='__main__':
    import sys
    if sys.argv[1]=='count':quantify()
    elif sys.argv[1]=='summarize':estimates();legacy()
    else:raise ValueError('expected count or summarize')
