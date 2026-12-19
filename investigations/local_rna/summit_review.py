# investigations/local_rna/summit_review.py
"""Review individual strong summit candidates and create plots from measured RNA."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from common import R,read,write
from summarize import get_membership,interval,contrast

HERE=Path(__file__).resolve().parent
RES=HERE/'results'
FIG=HERE/'figures'
RNA=R/'investigations/rna/tables'


def cases():
    x=read(RES/'per_site.tsv.gz').set_index('site_id')
    groups=get_membership()
    g=groups[(groups.early==1)&(groups.late==1)&groups.group.eq('R_gain')]
    keep=x.loc[g.index].copy()
    named=['Eomes','Sox11','Neurod6','Zic1','Sox2','Ebf1','Otx2','Tle4','Dach1','Nfia']
    chosen=keep.single_focal|keep.mut_only_repeated|keep.nearest_name.isin(named)
    chosen |= keep.index.isin(keep[keep.distal].nlargest(8,'effect_count').index)
    k=keep[chosen].copy()
    dna=g[['DNA','k4_d','k4_sep','atac_d','ring_d','down5','any_tss','exon','all_body']]
    k=k.join(dna)
    anno=read(RES/'local_annotation_M25.tsv.gz')
    ge=read(RNA/'salmon_adult_adjusted_genes.tsv').set_index('gene_id_unversioned')
    for site,row in k.iterrows():
        a=anno[(anno.chrom==row.chrom)&anno.kind.eq('gene')&anno.start.lt(row.center+500)&anno.end.gt(row.center-500)]
        if a.gene_id.nunique()!=1:continue
        gid=a.gene_id.item().split('.')[0]
        k.loc[site,'host_gene_id']=gid
        k.loc[site,'host_strand']=a.strand.item()
        if gid not in ge.index:continue
        r=ge.loc[gid]
        for col,new in [('gene_symbol','host_M10_name'),('baseMean','host_baseMean'),
                        ('log2FoldChange','host_log2FC'),('ci95_low_log2','host_log2FC_lo'),('ci95_high_log2','host_log2FC_hi')]:
            k.loc[site,new]=r[col]
    j=read(RES/'junctions_core_pooled.tsv.gz')
    j=j[j.site_id.isin(k.index)]
    for site,rows in j.groupby('site_id'):
        for cont in ['ctrl','mut']:
            k.loc[site,'junction_fragments_'+cont]=rows['fragments_'+cont].sum()
            k.loc[site,'novel_junction_fragments_'+cont]=rows.loc[~rows.known,'fragments_'+cont].sum()
    cols=['chrom','center','nearest_name','distal','core_context','genes_plus','genes_minus','DNA','k4_d','k4_sep','atac_d',
          'ctrl_total_raw','mut_total_raw','ctrl_total_nlibs','mut_total_nlibs','ctrl_plus_raw','mut_plus_raw','ctrl_minus_raw','mut_minus_raw',
          'ctrl_total_mean','mut_total_mean','effect_count','effect_log','effect_focal','effect_outward',
          'effect_minus_step','effect_plus_step','mut_only_repeated','single_focal','candidate_both_focal','any_tss','exon','all_body',
          'host_gene_id','host_strand','host_M10_name','host_baseMean','host_log2FC','host_log2FC_lo','host_log2FC_hi',
          'junction_fragments_ctrl','junction_fragments_mut','novel_junction_fragments_ctrl','novel_junction_fragments_mut']
    write(k[cols].reset_index(),RES/'summit_cases.tsv')
    counts=read(RES/'counts.tsv.gz')
    lib=counts[counts.site_id.isin(k.index)].merge(read(RES/'sample_normalization.tsv').rename(columns={'public_name':'sample'}),
        on='sample',validate='many_to_one')
    write(lib,RES/'summit_case_libraries.tsv')


def sensitivity():
    meta=read(RES/'tile_normalization.tsv').set_index('public_name')
    sites=read(RES/'sites.tsv').merge(read(RES/'context_M25.tsv'),on='site_id').set_index('site_id')
    g=get_membership()
    counts=read(RES/'counts.tsv.gz')
    counts['core']=counts.plus_core+counts.minus_core
    a=counts.pivot(index='site_id',columns='sample',values='core').loc[sites.index,meta.index].to_numpy()
    records=[]
    for (e,l,group),x in g.groupby(['early','late','group']):
        for name,idx in [('all',x.index),('distal',x.index[x.distal]),('distal_intergenic',x.index[x.distal&sites.loc[x.index,'intergenic_2kb']])]:
            loc=sites.index.get_indexer(idx)
            for norm in ['size_factor','depth_factor','mapped_factor','unique_factor']:
                y=a[loc]/meta[norm].to_numpy()
                rows=[('mean',y.mean(axis=0)),('log_of_mean',np.log2(y.mean(axis=0))),
                      ('mean_log1p',np.log2(1+y).mean(axis=0))]
                for key,series in rows:
                    records.append(dict(early=e,late=l,group=group,subset=name,n=len(loc),normalization=norm,metric=key,**contrast(series)))
    write(pd.DataFrame(records),RES/'summit_norm_sensitivity.tsv')


def controls():
    s=read(RES/'sites.tsv').merge(read(RES/'context_M25.tsv'),on='site_id')
    x=read(RES/'tss_control_sites.tsv').merge(s,on='site_id')
    x['isolated_opposite']=np.where(x.known_strand.eq('+'),x.n_gene_2kb_minus==0,x.n_gene_2kb_plus==0)
    records=[]
    for g,d in x.groupby('abundance_x'):
        for subset,z in [('all',d),('no_opposite_gene_2kb',d[d.isolated_opposite])]:
            records.append(dict(abundance=g,subset=subset,n=len(z),
                   sense_down=z.ctrl_sense_down.mean(),sense_up=z.ctrl_sense_up.mean(),
                   anti_up=z.ctrl_anti_up.mean(),n_sense_down_gt_up=int((z.ctrl_sense_down>z.ctrl_sense_up).sum())))
    write(pd.DataFrame(records),RES/'tss_control_summary.tsv')


def profile_data():
    with np.load(RES/'profiles.npz') as z:
        ids=pd.Index(z['site_id'])
        libs=pd.Index(z['sample'])
        base=z['base']
        bins=z['bins']
    meta=read(RES/'sample_normalization.tsv').set_index('public_name').loc[libs]
    sf=meta.size_factor.to_numpy()
    sites=read(RES/'sites.tsv').merge(read(RES/'context_M25.tsv'),on='site_id').set_index('site_id')
    g=get_membership().query('early==1 and late==1')
    records=[]
    for name,x in g.groupby('group'):
        for subset,idx in [('all',x.index),('distal',x.index[x.distal]),
                ('distal_intergenic',x.index[x.distal & sites.loc[x.index,'intergenic_2kb']]),
                ('distal_intronic',x.index[x.distal&sites.loc[x.index,'intronic_no_exon']])]:
            pos=ids.get_indexer(idx)
            a=base[pos].mean(axis=0)/sf[:,None,None]/250
            for j,lib in enumerate(libs):
                for strand,k in [('+',0),('-',1)]:
                    for i,(l,r) in enumerate(bins):
                        records.append(dict(group=name,subset=subset,n=len(idx),sample=lib,condition=meta.loc[lib,'condition'],
                                      strand=strand,start=l,end=r,depth=a[j,k,i]))
    d=pd.DataFrame(records)
    write(d,RES/'summit_profiles.tsv.gz',compression='gzip')
    return d


def figure():
    profile=profile_data()
    fx=read(RES/'effects.tsv.gz')
    det=read(RES/'detection.tsv')
    d=fx[(fx.early==1)&(fx.late==1)&fx.normalization.eq('size_factor')]
    n=det[(det.early==1)&(det.late==1)]
    fig,axes=plt.subplots(2,2,figsize=(11,7.6),layout='constrained')
    ax=axes[0,0]
    plotsets=[('all','All gain summits (144)'),('distal','Distal (100)'),
              ('distal_k4_strict','Distal, strict H3K4me3 (70)'),
              ('distal_intergenic_2kb','Distal, no gene ±2 kb (48)')]
    colors={'total_core_logmean':'#24556d','focal_log':'#be6f3d'}
    for i,(subset,label) in enumerate(plotsets):
        q=d[d.subset.eq(subset)&d.group.eq('R_gain')].set_index('metric')
        for j,key in enumerate(colors):
            row=q.loc[key]
            ax.errorbar(row.effect,i+(.15 if j else -.15),xerr=[[row.effect-row.lo],[row.hi-row.effect]],fmt='o',
                        color=colors[key],capsize=3,markersize=4)
    ax.set_yticks(range(len(plotsets)),[x[1] for x in plotsets]);ax.invert_yaxis()
    ax.axvline(0,color='.55',lw=.8);ax.grid(axis='x',alpha=.18)
    ax.set_xlabel('Mutant − control (log₂, 95% library interval)')
    ax.set_title('A  RNA at RING1B gains')
    ax.legend(handles=[Line2D([0],[0],marker='o',color=v,label=k,ms=5) for k,v in
            [('Core fragment mean',colors['total_core_logmean']),('Core/flank base ratio',colors['focal_log'])]],fontsize=8)
    ax=axes[0,1]
    for i,(subset,title) in enumerate([('distal','Distal gains'),('distal_intergenic_2kb','Distal intergenic gains')]):
        q=n[n.subset.eq(subset)&n.group.eq('R_gain')].iloc[0]
        for j,cont in enumerate(['ctrl','mut']):
            total=q.n_sites
            nz=q[f'n_{cont}_total_any'];detected=q[f'n_{cont}_total_5in3']
            y=2*i+j
            vals=[total-nz,nz-detected,detected]
            left=0
            for a,color in zip(vals,['#d0d6d9','#a3c0cd','#24556d']):
                if a:
                    ax.barh(y,a/total,left=left,color=color,height=.78)
                    if a/total>.025:ax.text(left+a/total/2,y,str(int(a)),ha='center',va='center',
                                           color='white' if color=='#24556d' else '#1b3038',fontsize=7 if a/total<.065 else 9)
                left+=a/total
    ax.set_yticks(range(4),['Distal C','Distal M','No gene ±2 kb C','No gene ±2 kb M'])
    ax.invert_yaxis();ax.set_xlim(0,1)
    ax.set_xlabel('Fraction of summits (counts shown)')
    ax.set_title('B  Central fragments per genotype')
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=c,label=l) for c,l in zip(['#d0d6d9','#a3c0cd','#24556d'],
           ['Zero','Detected, sparse','≥5 in ≥3 libraries'])],fontsize=8,loc='lower center',bbox_to_anchor=(.5,-.26),ncol=3)
    for ax,sub,title in zip(axes[1],['distal','distal_intergenic'],['C  Distal gains (100)','D  No annotated gene within 2 kb (48)']):
        q=profile[profile.group.eq('R_gain')&profile.subset.eq(sub)].copy()
        for (kind,strand),z in q.groupby(['condition','strand']):
            y=z.groupby('start').depth.mean()
            sign=1 if strand=='+' else -1
            ax.plot((y.index+125)/1000,sign*y,color='#24556d' if kind=='mut' else '#b57a4a',
                    ls='-' if kind=='mut' else '--',lw=1.6,label=('Mutant' if kind=='mut' else 'Control') if sign==1 else None)
        ax.axhline(0,color='.5',lw=.7)
        ax.axvspan(-.5,.5,color='#d9dce0',alpha=.4)
        ax.set_xlim(-2.5,2.5);ax.grid(axis='x',alpha=.15)
        ax.set_xlabel('Distance from summit (kb)')
        ax.set_ylabel('Aligned bases / bp / scaled library\n(+ above, − below)')
        ax.set_title(title);ax.legend(fontsize=8,frameon=False)
    fig.savefig(FIG/'summit_rna.pdf')
    fig.savefig(FIG/'summit_rna.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    cases()
    sensitivity()
    controls()
    figure()
