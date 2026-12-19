# investigations/local_rna/tile_cases.py
"""Inspect selected local RNA candidates in the genome-wide DNA panel."""
from pathlib import Path
from collections import defaultdict
import re,gzip
import numpy as np
import pandas as pd
import pysam
import bioframe as bf
from common import R,W,L,M,FA,read,write
from extract import local
from tile_summary import PANEL,GENES
from site_set import GTF10,GTF25

HERE=Path(__file__).resolve().parent
RES=HERE/'results'
RNA=R/'investigations/rna/tables'
STORE=W/'retained/local_rna/tiles'
BAM=L/'rnaseq/mouse/aligned'


def candidates():
    panel=pd.read_parquet(PANEL)
    y=pd.read_parquet(RES/'tile_per_window.parquet')
    assert y.chrom.equals(panel.chrom) and y.start.equals(panel.start)
    x=pd.concat([panel,y.drop(columns=['chrom','start','end'])],axis=1)
    a=x.gain11&x.flag_both&(x.train_test_focal|x.train_test_anti|x.both_directions)
    b=x.loss11&x.flag_both&(x.train_test_focal|x.train_test_anti|x.both_directions)
    c=x.gain11&x.flag_k4_alone&x.distal&~x.ring_tested&x.all_body.gt(2000)&x.train_test_focal
    d=x.loc[a|b|c].copy()
    d['site_id']='w'+d.index.astype(str)
    d['selection']=np.select([a.loc[d.index],b.loc[d.index],c.loc[d.index]],
                              ['gain_both_screen','loss_both_screen','gain_k4only_intergenic_screen'],default='')
    host=read(RNA/'salmon_adult_adjusted_genes.tsv')
    host=host[['gene_id_unversioned','gene_symbol','baseMean','log2FoldChange','ci95_low_log2','ci95_high_log2','padj']]
    host=host.add_prefix('hostmodel_')
    d['hostmodel_gene_id_unversioned']=d.host_id.str.split('.').str[0]
    d=d.merge(host,on='hostmodel_gene_id_unversioned',how='left',validate='many_to_one')
    write(d,RES/'tile_cases.tsv.gz',compression='gzip')
    print('candidates selected',len(d),d.selection.value_counts().to_dict(),flush=True)
    return d


def genes_near(sites,tag):
    # Include all genes whose body overlaps +/- 5kb, for junctions that can end far beyond this window.
    a=sites[['chrom','center']].assign(start=sites.center-5000,end=sites.center+5000)[['chrom','start','end']]
    if tag=='M25':
        gene=pd.read_parquet(GENES)
    else:
        gene=read(RNA/'gencode_vM10_genes_bed_coordinates.tsv')
    o=bf.overlap(a,gene[['chrom','start','end','gene_id']],how='inner')
    return set(o.gene_id_)


def annotation(sites,path,tag):
    ids=genes_near(sites,tag)
    rows=[]
    exon_map=defaultdict(list);junc=set()
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            c,source,kind,start,end,score,strand,frame,attr=line.rstrip('\n').split('\t')
            if kind not in ['gene','transcript','exon']:continue
            # GENCODE places gene_id first. Parse the field explicitly for the small selected set.
            m=re.match(r'gene_id "([^"]+)";',attr)
            if m is None or m.group(1) not in ids: continue
            a,b=int(start)-1,int(end)
            z=dict(re.findall(r'(\w+) "([^"]+)"',attr))
            number=re.search(r'exon_number (\d+);',attr)
            gid=z['gene_id'];tid=z.get('transcript_id','')
            rows.append(dict(chrom=c,start=a,end=b,strand=strand,kind=kind,gene_id=gid,gene_name=z['gene_name'],
                            transcript_id=tid,exon_number=int(number.group(1)) if number else np.nan))
            if kind=='exon':exon_map[(c,strand,tid)].append((a,b))
    for (c,strand,tid),spans in exon_map.items():
        spans=sorted(set(spans))
        for (_,b),(a,_) in zip(spans,spans[1:]):
            if b<a:junc.add((c,strand,b,a))
    a=pd.DataFrame(rows)
    assert set(a.loc[a.kind.eq('gene'),'gene_id'])==ids
    write(a,RES/f'tile_case_annotation_{tag}.tsv.gz',compression='gzip')
    print('annotation',tag,'genes',len(ids),'records',len(a),'junctions',len(junc),flush=True)
    return junc


def counts(sites,known10,known25):
    meta=read(RES/'sample_normalization.tsv')
    out=[];jrows=[];profiles=[]
    with pysam.FastaFile(str(FA)) as fasta:
        for sample in meta.itertuples():
            with pysam.AlignmentFile(BAM/f'{sample.public_name}_Aligned.sortedByCoord.out.bam','rb') as h:
                hdata=[]
                for site in sites.itertuples():
                    n,u,base,j,qc=local(h,site.chrom,site.center)
                    hdata.append(base)
                    assert qc['inconsistent_mates']==0
                    for (strand,left,right),(n,distinct) in j.items():
                        if min(abs(left-site.center),abs(right-site.center))>500:continue
                        key=(site.chrom,strand,left,right)
                        motif=fasta.fetch(site.chrom,left,left+2)+fasta.fetch(site.chrom,right-2,right)
                        if strand=='-':motif=motif.translate(str.maketrans('ACGTacgt','TGCAtgca'))[::-1]
                        motif=motif[:2].upper()+'-'+motif[2:].upper()
                        jrows.append(dict(site_id=site.site_id,chrom=site.chrom,strand=strand,left=left,right=right,
                                          motif=motif,M10=key in known10,M25=key in known25,
                                          sample=sample.public_name,condition=sample.condition,fragments=n,distinct=distinct,
                                          normalized=n/sample.size_factor))
                    for st,k in [('+',0),('-',1)]:
                        for i in range(base.shape[1]):
                            p=i*250-5000
                            profiles.append(dict(site_id=site.site_id,strand=st,start=p,end=p+250,
                                   sample=sample.public_name,condition=sample.condition,
                                   base_count=base[k,i],scaled_depth=base[k,i]/250/sample.size_factor))
            print('extracted',sample.public_name,len(hdata),'cases',flush=True)
    j=pd.DataFrame(jrows)
    # Recover STAR's reported junction support at those exact interbase coordinates.
    with_star=[]
    for sample,q in j.groupby('sample'):
        keyset=set(zip(q.chrom,q.left,q.right))
        d={}
        with (BAM/f'{sample}_SJ.out.tab').open() as f:
            for line in f:
                chrom,first,last,strand,motif,annotated,unique,multi,overhang=line.rstrip('\n').split('\t')
                key=(chrom,int(first)-1,int(last))
                if key in keyset:
                    d[key]=(int(strand),int(motif),int(annotated),int(unique),int(overhang))
        x=q.copy()
        vals=[d.get(k,(-1,-1,-1,0,0)) for k in zip(x.chrom,x.left,x.right)]
        x[['STAR_strand','STAR_motif','STAR_annotated','STAR_unique','STAR_max_overhang']]=np.array(vals)
        with_star.append(x)
    j=pd.concat(with_star,ignore_index=True)
    write(j,RES/'tile_case_junctions.tsv.gz',compression='gzip')
    write(pd.DataFrame(profiles),RES/'tile_case_profiles.tsv.gz',compression='gzip')
    keys=['site_id','chrom','strand','left','right','motif','M10','M25','condition']
    a=j.groupby(keys).agg(raw=('fragments','sum'),distinct=('distinct','sum'),
                            normalized=('normalized','sum'),nlib=('sample','nunique'),
                            STAR_unique=('STAR_unique','sum')).reset_index()
    d=a.pivot(index=keys[:-1],columns='condition').fillna(0)
    d.columns=['_'.join(k) for k in d.columns]
    d=d.reset_index()
    d['repeat_mut_only']=d.raw_ctrl.eq(0)&d.raw_mut.ge(3)&d.nlib_mut.ge(2)&d.distinct_mut.ge(3)
    write(d,RES/'tile_case_junctions_pooled.tsv')
    print('candidate junctions',len(d),'of which novel recurrent mutant-only',
          ((~d.M10)&(~d.M25)&d.repeat_mut_only).sum())


def library_counts(sites):
    meta=read(RES/'sample_normalization.tsv')
    index=sites.site_id.str[1:].astype(int).to_numpy()
    out=[]
    for row in meta.itertuples():
        with np.load(STORE/(row.public_name+'.npz')) as z:
            n=z['n'][index,:];j=z['j'][index,:];b=z['b'][index,:,:]
        for i,site in enumerate(sites.itertuples()):
            for strand,k in [('+',0),('-',1)]:
                out.append(dict(site_id=site.site_id,sample=row.public_name,pair=row.pair,condition=row.condition,
                     strand=strand,fragments=n[i,k],normalized=n[i,k]/row.size_factor,
                     junction_endpoints=j[i,k],core500_bases=b[i,k,7:9].sum(),
                     core1000_bases=b[i,k,6:10].sum(),flank_bases=b[i,k,:6].sum()+b[i,k,10:].sum()))
    write(pd.DataFrame(out),RES/'tile_case_libraries.tsv')


if __name__=='__main__':
    s=candidates()
    library_counts(s)
    j25=annotation(s,GTF25,'M25')
    j10=annotation(s,GTF10,'M10')
    counts(s,j10,j25)
