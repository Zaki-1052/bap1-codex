# investigations/architecture/code/range_plot.py
"""Continuous independent range comparison with per-sample decile estimates."""
from plots import *
from omics import load,omics,by_group,welch,CON

def run():
    d,b=load()
    pairs=read('public_u10_near.tsv.gz').set_index('idx').loc[d.index]
    x=(pairs.B56-pairs.B14).to_numpy()
    Y=omics(d)
    data={'range':np.split(pairs[LIB].to_numpy(),4,axis=1),'hmc':by_group(Y['hmc'])}
    f,ax=plt.subplots(2,2,figsize=(10.7,8.5))
    f.subplots_adjust(left=.103,right=.982,bottom=.185,top=.765,hspace=.415,wspace=.26)
    f.text(.033,.95,'Contact range changes predict regional 5hmCG differences',weight='bold',fontsize=16)
    f.text(.033,.90,'Normal granule cell development, P56 minus P14, defines the horizontal axis in every panel.\nContact range is the log₂ ratio of cis contacts at ≥10 Mb to those at 1–9 Mb.',fontsize=10.7,va='top',linespacing=1.35)
    table=d[['chrom','center']].copy()
    table['reference_log_range_change']=x
    rows=[]
    for i,(key,groups) in enumerate(data.items()):
        ok=np.isfinite(np.column_stack(groups)).all(axis=1)
        z0=x[ok];q=pd.qcut(z0,q=10,labels=False)
        for j,test in enumerate(['controlAge','interaction']):
            a=ax[i,j]
            color=CTL if i==0 else PURPLE
            title=['A    Control age change in contact range','B    Genotype × age for contact range',
                   'C    Control age change in 5hmCG','D    Genotype × age for 5hmCG'][2*i+j]
            style(a,title)
            a.set_ylabel(['Change in log₂ ratio','Percentage points'][i])
            a.axhline(0,color=GRAY,lw=.7,ls='--')
            coef=CON[test]
            y=np.column_stack([g.mean(1) for g in groups])@coef
            table[key+'_'+test]=y
            r=np.corrcoef(y[ok],z0)[0,1]
            a.scatter(z0,y[ok],s=6,lw=0,c='#617b8e',alpha=.26,rasterized=True)
            means=[]
            for k in range(10):
                v=z0[q==k]
                group_data=[u[ok][q==k].mean(0) for u in groups]
                ref=welch(group_data,coef)
                means.append([v.mean(),ref['estimate'],ref['lo'],ref['hi']])
                rows.append(dict(assay=key,contrast=test,decile=k+1,n=len(v),x=v.mean(),**ref))
            median,mean,lo,hi=np.array(means).T
            a.plot(median,mean,color=color,lw=1.6)
            a.vlines(median,lo,hi,color=color,lw=1.7)
            a.scatter(median,mean,color=color,s=21,zorder=3)
            a.text(.025,.935,f'r = {r:+.3f}     {ok.sum():,} bins',transform=a.transAxes,
                   fontsize=10,va='center',bbox=dict(facecolor='white',lw=0,alpha=.84))
            if i==1:a.set_xlabel('Normal change in log₂ ratio')
            a.margins(.055,.145)
    f.text(.032,.088,'Blue-gray points are 1 Mb regions. Colored points give decile means with 95% library intervals. The interaction is the\nadult minus early difference in mutant minus control. Each group has three Hi-C or four evoC libraries. Ages differ\nbetween studies. The spatial correlation describes genomic regions within these cohorts.',va='center',fontsize=10)
    write(table.reset_index(),'range_plot_values.tsv.gz')
    write(pd.DataFrame(rows),'range_deciles.tsv')
    finish(f,'range')
if __name__=='__main__':run()
