# investigations/cell_identity/splice.py
"""Inspect Eomes coding and alternative junctions from existing aligned adult BAMs."""
from collections import defaultdict
import re,gzip,os
from pathlib import Path
import pandas as pd
import numpy as np
import pysam
from panels import RNA,score_model
from reference import save

src=Path(os.environ.get('LAB_2','/data2/rs_256'))/'rnaseq/mouse'
gtfs={'M10':src/'gencode.vM10.annotation.gtf',
      'M25':Path(os.environ['REPOS'])/'mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz'}
chrom='chr9'
start,end=118478211,118486132
features=[]
for version,path in gtfs.items():
    with (gzip.open(path,'rt') if path.name.endswith('.gz') else open(path)) as f:
        for line in f:
            if not line.startswith('chr9\t'):continue
            c,_,kind,a,b,_,strand,_,attr=line.rstrip().split('\t')
            a,b=int(a)-1,int(b)
            if b<=start or a>=end:continue
            tags=dict(re.findall(r'([A-Za-z_]+) "([^"]+)"',attr))
            features.append(dict(version=version,kind=kind,chrom=c,start=a,end=b,strand=strand,
                                 gene=tags['gene_name'],tid=tags.get('transcript_id'),ttype=tags.get('transcript_type')))
f=pd.DataFrame(features)
save(f,'annotation.tsv')
print(f.query("kind=='gene'").to_string(index=False))
assert set(f.gene)=={'Eomes','Gm33460'}
g=f.loc[f.gene.eq('Eomes')].drop(columns=['version']).drop_duplicates()
assert len(g)*2==f.gene.eq('Eomes').sum() and g.strand.eq('+').all()
complete=set(g.loc[g.kind.eq('start_codon'),'tid'])&set(g.loc[g.kind.eq('stop_codon'),'tid'])
junc=defaultdict(set)
for tid,h in g.groupby('tid'):
    ex=h.loc[h.kind.eq('exon')].sort_values('start')
    print(tid,tid in complete,'CDS length',sum((h.end-h.start)[h.kind=='CDS']))
    for coord in zip(ex.end[:-1],ex.start[1:]):junc[coord].add(tid)
print('Junctions',junc)
assert len(complete)==2 and len(junc)==6
target=sorted(junc)
assert all(target[-2][0]==target[-1][0] and junc[i].issubset(complete) for i in target[-2:])
meta=pd.read_table(RNA/'public_rnaseq_biology.tsv').set_index('public_name')
meta['stratum']=meta[['sex','age_days','birth_date','collection_date']].astype(str).agg('/'.join,axis=1)
all_quant=[]
for name,s in meta.iterrows():
    path=Path(os.environ['WORK'])/'retained/rna/public_salmon'/s.accession/'quant.sf'
    q=pd.read_table(path)
    q=q.loc[q.Name.isin(g.tid)].copy()
    assert len(q)==3
    all_quant.append(q.assign(sample=name,complete=q.Name.isin(complete),stage=s.stage,condition=s.condition))
quant=pd.concat(all_quant)
save(quant,'isoform_estimates.tsv')
fits=[]
for age,m in meta.groupby('stage'):
    for label,k in [('complete',True),('incomplete',False)]:
        values=quant.loc[quant.complete.eq(k)].groupby('sample').TPM.sum().loc[m.index]
        fits.append(dict(stage=age,feature='Salmon_TPM_'+label,ctrl=values[m.condition.eq('ctrl')].sum(),
                         mut=values[m.condition.eq('mut')].sum(),**score_model(np.log2(.1+values.to_numpy()),m,True)))
meta=meta.loc[meta.stage.eq('adult')]
size=pd.read_table(RNA/'adult_te_size_factors.tsv').set_index('sample').size_factor.loc[meta.index]
prior=pd.read_table(RNA/'adult_targeted_gene_body_counts.tsv').query("gene_symbol=='Eomes'").set_index('sample')
rows=[];jrows=[]
for name,s in meta.iterrows():
    sj={}
    with (src/'aligned'/f'{name}_SJ.out.tab').open() as f:
        for line in f:
            if not line.startswith('chr9\t'):continue
            _,a,b,st,motif,ann,uni,multi,over=line.split()
            if int(b)>start and int(a)<=end:sj[(int(a)-1,int(b))]=int(uni)
    blocks=defaultdict(list)
    skipped=defaultdict(set)
    antisense=set()
    with pysam.AlignmentFile(src/'aligned'/f'{name}_Aligned.sortedByCoord.out.bam','rb') as bam:
        for r in bam.fetch(chrom,start,end):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_qcfail:continue
            if not r.has_tag('NH') or r.get_tag('NH')!=1 or r.is_read1==r.is_read2:continue
            bs=r.get_blocks()
            if not any(x<end and y>start for x,y in bs):continue
            key=r.query_name
            if r.is_read1!=r.is_reverse:
                antisense.add(key)
                continue
            blocks[key]+=bs
            pos=r.reference_start
            for op,n in r.cigartuples:
                if op==3:skipped[(pos,pos+n)].add(key)
                if op in (0,2,3,7,8):pos+=n
            assert pos==r.reference_end
    def count(intervals):
        return sum(any(l<b and a<h for l,h in bs for a,b in intervals) for bs in blocks.values())
    def coords(kind):
        return g.loc[g.kind.eq(kind)&g.tid.isin(complete),['start','end']].values.tolist()
    nspliced=len(set.union(set(),*skipped.values()))
    assert (len(blocks),len(antisense),nspliced)==tuple(prior.loc[name,['n_fragments_gene_body','n_antisense_fragments','n_spliced_fragments']])
    entry=dict(sample=name,condition=s.condition,size_factor=size[name],sense=len(blocks),antisense=len(antisense),
               spliced=nspliced,CDS=count(coords('CDS')),start_codon=count(coords('start_codon')),
               stop_codon=count(coords('stop_codon')),last_junction=len(skipped[target[-2]]|skipped[target[-1]]),
               before_incomplete_TSS=count([(start,118478860)]),opposite_Gm33460=count([(118485558,end)]),
               outside_antisense=count([(start,118485558)]),terminal_overlap_only=len(blocks)-count([(start,118485558)]))
    for j in sorted(set(skipped)|set(sj)|set(junc)):
        n=len(skipped[j])
        jrows.append(dict(sample=name,condition=s.condition,intron_start=j[0],intron_end=j[1],transcripts=','.join(sorted(junc.get(j,[]))),
                          n_frag=n,star_unique=sj.get(j,0)))
        if j in target:entry['J'+str(target.index(j)+1)]=n
    rows.append(entry)
z=pd.DataFrame(rows).set_index('sample')
save(z.reset_index(),'adult_features.tsv')
a=pd.DataFrame(jrows)
save(a,'adult_junctions.tsv')
print(a.groupby(['intron_start','intron_end','condition'])[['n_frag','star_unique']].sum())
for feat in z.columns[2:]:
    values=z[feat]
    if values.mean()<2:continue
    fits.append(dict(stage='adult',feature=feat,ctrl=values[meta.condition.eq('ctrl')].sum(),
                     mut=values[meta.condition.eq('mut')].sum(),**score_model(np.log2(.5+(values/size).to_numpy()),meta,True)))
results=pd.DataFrame(fits)
print(results.round(4).to_string(index=False))
save(results,'feature_effects.tsv')
