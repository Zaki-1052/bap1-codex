# investigations/local_rna/junctions.py
"""Local splice and first-exon checks for the selected RING1B summits."""
from common import R,L,read,write
from pathlib import Path
import numpy as np
import pandas as pd
import pysam
from collections import defaultdict
from extract import filter_read,strand_of,merge,cigar_junctions
from summarize import get_membership,subsets

HERE=Path(__file__).resolve().parent
RES=HERE/'results'
RNA=R/'investigations/rna/tables'
BAM=L/'rnaseq/mouse/aligned'


def junction_table(sites):
    j=read(RES/'junctions.tsv.gz')
    j['distance']=np.minimum((j.left-j.center).abs(),(j.right-j.center).abs())
    j=j[j.distance<=500].copy()
    for tag in ('M10','M25'):
        ref=read(RES/f'known_junctions_{tag}.tsv.gz').assign(**{tag:True})
        j=j.merge(ref,on=['chrom','strand','left','right'],how='left',validate='many_to_one')
        j[tag]=j[tag].eq(True)
    j['known']=j.M10|j.M25
    meta=read(RES/'sample_normalization.tsv').rename(columns={'public_name':'sample'})
    j=j.merge(meta[['sample','condition','size_factor']],on='sample',validate='many_to_one')
    j['norm']=j.fragments/j.size_factor
    write(j,RES/'junctions_core_annotated.tsv.gz',compression='gzip')
    idx=['site_id','chrom','center','strand','left','right','distance','M10','M25','known']
    q=j.groupby(idx+['condition']).agg(fragments=('fragments','sum'),
         nlibs=('sample','nunique'),distinct=('distinct','sum'),norm_sum=('norm','sum')).reset_index()
    d=q.pivot(index=idx,columns='condition',values=['fragments','nlibs','distinct','norm_sum']).fillna(0)
    d.columns=['_'.join(c) for c in d.columns]
    d=d.reset_index().merge(sites.reset_index(),on=['site_id','chrom','center'],validate='many_to_one')
    d['repeat_new_mut']=(~d.known)&d.fragments_mut.ge(3)&d.nlibs_mut.ge(2)&d.distinct_mut.ge(3)
    d['repeat_new_ctrl']=(~d.known)&d.fragments_ctrl.ge(3)&d.nlibs_ctrl.ge(2)&d.distinct_ctrl.ge(3)
    write(d,RES/'junctions_core_pooled.tsv.gz',compression='gzip')
    out=[]
    for (e,l,group),g in get_membership().groupby(['early','late','group']):
        for sub,ids in subsets(sites,g).items():
            r=d[d.site_id.isin(ids)]
            if not len(ids):continue
            rec=dict(early=e,late=l,group=group,subset=sub,n_sites=len(ids))
            for cont in ('ctrl','mut'):
                for key,m in [('all',np.ones(len(r),bool)),('novel',~r.known),('known',r.known)]:
                    x=r[m&r[f'fragments_{cont}'].gt(0)]
                    rec[f'n_{cont}_{key}_sites']=x.site_id.nunique()
                    rec[f'n_{cont}_{key}_local_junctions']=len(x)
                    rec[f'raw_{cont}_{key}_junction_fragments']=int(x[f'fragments_{cont}'].sum())
                x=r[r[f'repeat_new_{cont}']]
                rec[f'n_{cont}_repeat_novel_sites']=x.site_id.nunique()
                rec[f'n_{cont}_repeat_novel_junctions']=len(x)
                rec[f'n_{cont}_repeat_novel_only']=x.loc[x[f'fragments_{"mut" if cont=="ctrl" else "ctrl"}'].eq(0),'site_id'].nunique()
            out.append(rec)
    write(pd.DataFrame(out),RES/'junction_frequency.tsv')


def intersection_blocks(x,lo,hi):
    return [(max(a,lo),min(b,hi)) for a,b in x if a<hi and b>lo]


def difference_blocks(a,b):
    remaining=[]
    for lo,hi in a:
        rest=[(lo,hi)]
        for x,y in b:
            seg=[]
            for l,r in rest:
                if y<=l or x>=r:seg.append((l,r));continue
                if x>l:seg.append((l,x))
                if y<r:seg.append((y,r))
            rest=seg
        remaining.extend(rest)
    return remaining


def first_exons(sites):
    """First exon and first-only exon segment overlap around known starts within 500 bp of each summit."""
    anno=read(RES/'local_annotation_M25.tsv.gz')
    regions=[]
    genes=[]
    for site in sites[sites.group.ne('TSS_control')].itertuples():
        x=anno[(anno.chrom==site.chrom)&anno.start.lt(site.center+5000)&anno.end.gt(site.center-5000)]
        tr=x[x.kind.eq('transcript')].copy()
        tr['tss']=np.where(tr.strand.eq('+'),tr.start,tr.end-1)
        tr=tr[(tr.tss-site.center).abs().le(500)]
        all_first=x[x.kind.eq('exon')&x.exon_number.eq(1)]
        selected=all_first[all_first.transcript_id.isin(tr.transcript_id)]
        for strand in ('+','-'):
            a=selected[selected.strand.eq(strand)]
            if not len(a):continue
            # First exon from a start close to this site, clipped to the 2 kb window.
            spans=merge(intersection_blocks(list(zip(a.start,a.end)),site.center-1000,site.center+1000))
            # All annotated nonfirst exons of the same strand.
            off=x[x.kind.eq('exon')&x.strand.eq(strand)&x.exon_number.ne(1)]
            other=merge(intersection_blocks(list(zip(off.start,off.end)),site.center-1000,site.center+1000))
            unique=difference_blocks(spans,other)
            bp=sum(b-a for a,b in spans);ubp=sum(b-a for a,b in unique)
            first_donor=sorted(set(a.end if strand=='+' else a.start))
            regions.append(dict(site_id=site.Index,chrom=site.chrom,center=site.center,strand=strand,
                 bp=bp,bp_first_only=ubp,spans=spans,first_only=unique,first_donor=first_donor,
                 n_transcripts=a.transcript_id.nunique(),genes=','.join(sorted(a.gene_name.unique()))))
            for row in a.itertuples():
                genes.append(dict(site_id=site.Index,strand=strand,transcript_id=row.transcript_id,gene_id=row.gene_id,
                                  gene_name=row.gene_name,start=row.start,end=row.end))
    reg=pd.DataFrame(regions)
    write(pd.DataFrame(genes),RES/'first_exon_models.tsv')
    write(reg,RES/'first_exon_regions.tsv')
    meta=read(RES/'sample_normalization.tsv').rename(columns={'public_name':'sample'})
    counts=[]
    def overlap(blocks,regions):return any(a<y and b>x for a,b in blocks for x,y in regions)
    for sample in meta.itertuples():
        with pysam.AlignmentFile(BAM/f'{sample.sample}_Aligned.sortedByCoord.out.bam','rb') as h:
            for row in reg.itertuples():
                total=set();first_only=set();splice=set()
                for r in h.fetch(row.chrom,row.center-1000,row.center+1000):
                    if not filter_read(r) or strand_of(r)!=row.strand:continue
                    blocks=r.get_blocks()
                    if overlap(blocks,row.spans):
                        total.add(r.query_name)
                        if any((j[0] if row.strand=='+' else j[1]) in row.first_donor for j in cigar_junctions(r)):
                            splice.add(r.query_name)
                    if overlap(blocks,row.first_only):first_only.add(r.query_name)
                assert first_only<=total and splice<=total
                counts.append(dict(site_id=row.site_id,strand=row.strand,sample=sample.sample,
                    condition=sample.condition,first=len(total),first_only=len(first_only),first_splice=len(splice),
                    sf=sample.size_factor))
    d=pd.DataFrame(counts)
    write(d,RES/'first_exon_counts.tsv.gz',compression='gzip')
    for k in ['first','first_only','first_splice']:
        d[k+'_norm']=d[k]/d.sf
    a=d.groupby(['site_id','strand','condition']).agg(
        **{k:(k,'sum') for k in ['first','first_only','first_splice']},
        **{k+'_norm':(k+'_norm','mean') for k in ['first','first_only','first_splice']}).reset_index()
    q=a.pivot(index=['site_id','strand'],columns='condition').fillna(0)
    q.columns=['_'.join(col) for col in q.columns]
    q=q.reset_index().merge(reg,on=['site_id','strand'],validate='one_to_one')
    write(q,RES/'first_exon_pooled.tsv')
    print('first exon sites',reg.site_id.nunique(),'strand intervals',len(reg),'library records',len(d))


if __name__=='__main__':
    sites=read(RES/'sites.tsv').merge(read(RES/'context_M25.tsv'),on='site_id',validate='one_to_one').set_index('site_id')
    sites['core_exonic']=(sites.n_exon_plus+sites.n_exon_minus)>0
    sites['core_stratum']=np.select([sites.core_context.eq('none'),sites.core_context.eq('both'),sites.core_exonic,sites.intronic_no_exon],
        ['none','both','exon','unique_intron'],default='other_gene')
    junction_table(sites)
    first_exons(sites)
