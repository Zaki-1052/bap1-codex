# reviews/mixture_critique/figure.py
"""Compare within-source DNA contrasts, retaining measured laboratory pools."""
import matplotlib
import matplotlib.pyplot as plt
import numpy as np

from measurements import OUT,read,save,SEVEN

SOURCE=['ctrl','mut','P12','P12mut','P7','P21',*SEVEN]
DISPLAY=['Adult control','Adult mutant','P12 control','P12 mutant','P7 granule precursors',
         'P21 granule nuclei','Granule','Purkinje','Golgi','MLI','MLI Cdh22','Bergmann glia','Oligodendrocytes']
LAB=['adult_C','adult_M','P12_C','P12_M']
COLOR=['#184C6D','#AE382D','#184C6D','#AE382D','#00765A','#00765A']+['#4F5E6E']*7


def measured():
    def read_primary(file):
        t=read(OUT/file)
        return t[(t.mature==7)&(t.additional==False)&(t.coverage=='five')]
    summary=read_primary('laas_summary.tsv')
    levels=read_primary('laas_levels.tsv')
    table=[]
    for pct in [100,10]:
        profile=summary[summary.pct==pct].set_index('term')
        panel=levels[levels.pct==pct]
        for i,key in enumerate(SOURCE):
            row=profile.loc[key+'_D']
            means=panel.groupby('arm')[key].mean()
            np.testing.assert_allclose(row.value,means.A-means.B,atol=1e-8)
            extra={}
            if i<4:
                batch=panel.screen.astype(str).str[int(i<2)].astype(int)
                each=panel.assign(holdout=3-batch)
                for rep in [1,2]:
                    for sex in ['F','M']:
                        mean=each[each.holdout==rep].groupby('arm')[LAB[i]+'_'+sex].mean()
                        extra[f'{sex}{rep}']=mean.A-mean.B
                np.testing.assert_allclose(row.value,np.mean(list(extra.values())),atol=1e-8)
            table.append(dict(pct=pct,source=key,label=DISPLAY[i],minimum_A=int(row.n_A),minimum_B=int(row.n_B),
                              A=means.A,B=means.B,contrast=row.value,lower=row.low,upper=row.high,**extra))
    return save(table,'plotted.tsv')


def plot():
    print(matplotlib.__version__)
    data=measured()
    f,axes=plt.subplots(1,2,figsize=(11.5,7.8))
    f.subplots_adjust(left=.208,right=.925,bottom=.222,top=.805,wspace=.32)
    f.text(.025,.953,'Two sets of normal-gain windows separate in adult mutant DNA',
           fontsize=16,fontweight='bold',color='#192D3B')
    f.text(.025,.914,'A has higher H3K4me3 and RING1B. B has lower H3K27ac. Each column compares identical CpGs across all rows.',
           fontsize=10.1,color='#314559')
    pos=np.array([0,1,2,3,4.6,5.6,*np.arange(7.2,14.1)])
    for ax,pct in zip(axes,[100,10]):
        t=data.query('pct==@pct').reset_index(drop=True)
        lo,hi=t.contrast.iloc[6:].min(),t.contrast.iloc[6:].max()
        ax.axvspan(lo,hi,facecolor='#E6EDF1',zorder=-2,edgecolor='none')
        ax.axvline(0,color='#7C8F9E',lw=.9,zorder=-1)
        for y in [3.8,6.4]:ax.axhline(y,color='#CAD4D9',lw=.9,zorder=-1)
        for i,row in t.iterrows():
            c=COLOR[i]
            ax.plot([row.lower,row.upper],[pos[i]]*2,c=c,lw=1.55,solid_capstyle='round')
            ax.plot([row.contrast],[pos[i]],marker='o',ms=6.5,c=c,mec='white',mew=.7)
            ax.text(1.025,pos[i],f'{row.contrast:+.1f}',va='center',transform=ax.get_yaxis_transform(),
                    fontsize=9.4,color=c)
            if i<4:
                for k,label in enumerate(['F1','M1','F2','M2']):
                    ax.plot(row[label],pos[i]+[-.28,-.15,.15,.28][k],marker='o',ms=3.5,
                            markerfacecolor='none',markeredgecolor=c,markeredgewidth=.85)
        ax.set_yticks(pos,DISPLAY if pct==100 else ['']*len(pos))
        ax.tick_params(axis='y',length=0,pad=9,labelsize=10)
        ax.tick_params(axis='x',length=0,labelsize=9)
        ax.set_ylim(13.95,-.8)
        ax.set_xlim(-55,20)
        ax.set_xticks(range(-50,21,10))
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#CED9DF',alpha=.6,lw=.55)
        for spine in ax.spines.values():spine.set_visible(False)
        ax.set_xlabel('A minus B   •   percentage points of modified CG',fontsize=9.6,labelpad=7)
        title='All selected windows' if pct==100 else 'Strongest tenth in the other batch'
        n,m=t.iloc[0][['minimum_A','minimum_B']]
        ax.text(0,1.095,title,fontsize=11.6,fontweight='bold',transform=ax.transAxes,color='#192D3B')
        ax.text(0,1.042,f'At least {n:,} A and {m:,} B windows per split',fontsize=9.4,
                transform=ax.transAxes,color='#4F5E6E')
    f.text(.024,.116,'Filled dots are means. Horizontal bars span the central 95% of chromosome resamples. Open circles show the four observed',fontsize=9.5)
    f.text(.024,.089,'pools per condition. Shading marks the range of the seven mature cell classes. Differences in chemistry and age can shift levels.',fontsize=9.5)
    f.text(.024,.044,'Lab evoC   /   Laas et al. BS-only reads in Methbase, P7 and P21   /   Liu et al. adult nuclei   /   Four overlapping selections',fontsize=8.9,color='#4F5E6E')
    for ext in ['pdf','png']:f.savefig(OUT/f'profiles.{ext}',dpi=185)
    print(data.round(3).to_string(index=False))


if __name__=='__main__':plot()
