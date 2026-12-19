# investigations/evoc_support/figure.py
"""Render the sharp loss of evoC coverage at FIX spans and WGBS recovery in the pilot."""
from focus import *
from graphics import *
from matplotlib.ticker import MultipleLocator,FormatStrFormatter

COLORS={'P12':'#4b5cab','adult':'#007a69','pilot':'#b4522e'}
LABELS={'P12':'P12 evoC · 8 pools','adult':'Adult evoC · 8 pools','pilot':'Adult WGBS · 4 pilot mice'}


def source():
    x=read(TAB/'focus.tsv')
    rows=[]
    for gene in ['Rims1','Auts2']:
        patch=x[(x.name==gene)&(x.section=='patch')].iloc[0]
        chrom=patch.chrom
        first,last=int(patch.start),int(patch.end)
        edges=np.arange(first-250000,last+265000,15000)
        with np.load(TARGET/(chrom+'.npz')) as z:
            seq=z['pos'];y=z['counts'].astype('i8').sum(2)
            assert z['samples'].tolist()==SAMPLES
        i=seq.searchsorted(edges)
        n=np.diff(i)
        print(gene,"bins lacking reference CpGs",int(sum(n==0)),flush=True)
        for stage in [*LOC,'pilot']:
            for sample in (SAMPLES if stage=='pilot' else list(tiles.BIO[tiles.BIO.stage==stage].sample_id)):
                if stage=='pilot':
                    measured=seq[y[:,SAMPLES.index(sample)]>0]
                else:
                    f=LOC[stage]/(sample+'.genome.modc_quant.tsv.gz')
                    with pysam.TabixFile(str(f)) as db:
                        records=[s.split('\t') for s in db.fetch(chrom[3:],int(edges[0]),int(edges[-1]))]
                    measured=np.array([int(a[1])-1 for a in records if int(a[2])+int(a[5])>0])
                    np.testing.assert_array_equal(seq[seq.searchsorted(measured)],measured)
                count=np.diff(measured.searchsorted(edges))
                assert (count<=n).all()
                for j,k in enumerate(count):
                    rows.append(dict(gene=gene,chrom=chrom,stage=stage,sample=sample,start=edges[j],end=edges[j+1],
                                     ref=n[j],observed=k,pct=100*k/n[j] if n[j] else np.nan))
    result=pd.DataFrame(rows)
    write(result,TAB/'locus_plot.tsv.gz')
    return x,result


def draw(x,d):
    fig=plt.figure(figsize=(11.9,5.25))
    gs=fig.add_gridspec(nrows=3,ncols=2,width_ratios=[1,1.27],height_ratios=[.65,1.7,1.55],
                 left=.084,right=.988,bottom=.235,top=.865,hspace=.11,wspace=.12)
    fig.text(.03,.972,'evoC coverage drops across two regions duplicated on FIX patches',size=15.2,weight='bold',va='top')
    for col,gene in enumerate(['Rims1','Auts2']):
        g=x[(x.name==gene)&(x.section=='gene')].iloc[0]
        patch=x[(x.name==gene)&(x.section=='patch')].iloc[0]
        data=d[d.gene==gene]
        axes=[fig.add_subplot(gs[i,col]) for i in range(3)]
        left,right=data.start.min()/1e6,data.end.max()/1e6
        for i,ax in enumerate(axes):
            ax.set_xlim(left,right)
            ax.axvspan(patch.start/1e6,patch.end/1e6,color='#eeeaf5',lw=0,zorder=-2)
            ax.xaxis.set_major_locator(MultipleLocator(.2 if not col else .3))
            ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
            if i!=2:ax.tick_params(axis='x',labelbottom=False,bottom=False);ax.spines['bottom'].set_visible(False)
            if i==0:
                for spine in ax.spines.values():spine.set_visible(False)
                ax.set_yticks([]);ax.set_ylim(-1.,1.)
                ax.set_title(('A    ' if not col else 'B    ')+gene+'     ·     '+f'{g.nref:,} reference CpGs',loc='left',pad=4)
                ax.annotate('',xy=(g.start/1e6,.25),xytext=(g.end/1e6,.25),
                            arrowprops=dict(arrowstyle='-|>',lw=1.45,color=INK,shrinkA=0,shrinkB=0))
                ax.text((patch.start+patch.end)/2e6,-.42,patch.source+'   (aligned span)',ha='center',va='center',fontsize=8,color='#60498a')
                continue
            ax.set_ylim(-3,104);ax.set_yticks([0,50,100])
            reference(ax)
            if col==0:ax.set_ylabel('evoC (%)' if i==1 else 'WGBS (%)')
            for stage in (['adult','P12'] if i==1 else ['pilot']):
                q=data[data.stage==stage]
                color=COLORS[stage]
                frame=q.pivot(index='start',columns='sample',values='pct')
                mid=(frame.index.to_numpy()+7500)/1.e6
                ax.plot(mid,frame.to_numpy(),lw=.6,alpha=.38,color=color)
                ax.plot(mid,frame.mean(axis=1),color=color,lw=(2.1 if stage=='adult' else 1.4),ls='--' if stage=='P12' else '-')
            if i==1:
                ax.text((g.start+g.end)/2e6,54,f'{g.adult_calls:,} adult calls in the gene body',fontsize=9.3,
                        ha='center',va='center',color=INK,weight='bold',bbox=dict(facecolor='#eeeaf5',edgecolor='none',pad=1.8))
            if i==2:ax.set_xlabel(g.chrom+' position in mm10 (Mb)')
    fig.legend(handles=[Line2D([],[],label=LABELS[k],lw=2,color=v,ls='--' if k=='P12' else '-') for k,v in COLORS.items()],
               loc='lower center',bbox_to_anchor=(.51,.066),ncols=3,fontsize=9.6)
    fig.text(.03,.033,'Percent of reference CpGs with ≥1 call per library in 15 kb bins. Fine lines show individual libraries, bold lines their means. Gaps have no CpGs.',fontsize=9,color=SOFT)
    fig.text(.03,.002,'Shading marks a FIX alignment on the primary chromosome. All four WGBS mice contributed to the pooled adult evoC samples.',fontsize=9,color=SOFT)
    save(fig,HERE/'figures/patches')


if __name__=='__main__':draw(*source())
