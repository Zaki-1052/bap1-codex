# reviews/synthesis_maturation/code/figure.py
"""Plot the independently recounted common CGs in the enlarged normal comparison."""
from model import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import ticker
from compare import BOOT, summary
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,
                     'axes.spines.left':False,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'age_cg',
                     'font.size':10,'axes.labelsize':10})
PROFILES=[
 ('P7','P5–7 precursors','Laas'),('P21','P21 granule','Laas'),('Granule','P56–63 granule','Liu'),
 ('weeks7','7 weeks','He'),('weeks79','79 weeks','He'),
 ('P12_C','P12 control','Lab'),('P12_M','P12 mutant','Lab'),
 ('adult_C','Adult control','Lab'),('adult_M','Adult mutant','Lab')]
names=['KR','Ac','core','outer','D']
def build():
    t=read(OUT/'extended_sums.tsv.gz')
    v=read(OUT/'extended_levels.tsv')
    scans=[]
    rows=[]
    individuals=[]
    for label,caption,author in PROFILES:
        cols=[label+s for s in ['a','b']] if author=='He' else [label]
        arms=[]
        for assignment,g in t.groupby('assignment'):
            d=[]
            for arm,z in [('KR','core'),('Ac','core'),('KR','outer'),('Ac','outer')]:
                f=g[g.arm.eq(arm)&g.band.eq(z)].sort_values('chrom')
                assert len(f)==19 and np.array_equal(f.chrom,np.arange(1,20))
                d.append(BOOT@f[cols].values/(BOOT@f[['weight']].values))
            expected=np.stack([d[0],d[1],d[1]-d[0],d[3]-d[2],d[1]-d[0]-d[3]+d[2]],axis=-1)
            arms.append(expected.mean(axis=1))
            for j,col in enumerate(cols):
                pool=col if author!='Lab' else assignment[3]+str(3-int(assignment[1 if label.startswith('P12') else 2]))
                individuals.append(dict(profile=label,assignment=assignment,pool=pool,**dict(zip(names,expected[0,j]))))
        m=np.mean(arms,axis=0)
        scans.append(m)
        for j,k in enumerate(names):rows.append(dict(profile=label,label=caption,source=author,metric=k,**summary(m[:,j])))
    delta=[]
    for name,quantity in [('early',scans[6]-scans[5]),('adult',scans[8]-scans[7]),
                          ('interaction',scans[8]-scans[7]-scans[6]+scans[5])]:
        for j,k in enumerate(names):delta.append(dict(term=name,metric=k,**summary(quantity[:,j])))
    write(delta,'extended_changes.tsv')
    a=write(rows,'figure_values.tsv')
    b=pd.DataFrame(individuals).groupby(['profile','pool'])[names].mean().reset_index()
    write(b,'figure_samples.tsv')
    # Verify per-sample means against overall values. Two technical lanes cannot add samples.
    np.testing.assert_allclose(a.pivot(index='profile',columns='metric',values='mean')[names],
                               b.groupby('profile')[names].mean(),atol=1e-7)
    q=read(OUT/'extended_bounds.tsv').set_index('profile')
    for profile,d in a[a.metric=='D'].groupby('profile'):
        if profile.startswith('weeks'):continue
        assert abs(q.at[profile,'mean']-d['mean'].item())<1e-7
    print(a.pivot(index='profile',columns='metric',values='mean').round(3).to_string())
    print(pd.DataFrame(delta).round(3).to_string(index=False))
    print(v.groupby('arm').n.agg(['min','max']).to_string())
    return a,b

def render(a,b):
    fig=plt.figure(figsize=(13.3,7.65),facecolor='white')
    fig.subplots_adjust(left=.207,right=.97,bottom=.243,top=.724,wspace=.158)
    axes=fig.subplots(1,2,sharey=True)
    navy='#102f47'; grey='#50637a'; light='#dbe3eb'
    fig.text(.024,.942,'Normally similar gains in modified CG diverge after Bap1 loss',
             fontsize=17.5,fontweight='bold',color=navy)
    fig.text(.024,.892,'At sites matched for control DNA and the measured H2AK119ub rise, the centers agree in three external studies.',
             color=grey,fontsize=11.5)
    coords=np.array([9.4,8.4,7.4,6.4,5.4,3.8,2.8,1.45,.45])
    for col,(ax,items) in enumerate(zip(axes,[('KR','Ac'),('core','outer')])):
        colors=['#883d74','#007a77'] if col==0 else ['#175894','#c06919']
        titles=['A    Modified CG in the 500 bp core','B    Difference between groups (Ac − KR)']
        labels=['H3K4me3 and RING1B higher (KR)','H3K27ac lower (Ac)'] if col==0 else ['Core','3–12.5 kb on either side']
        ax.set_title(titles[col],loc='left',fontsize=12,fontweight='bold',pad=48,color=navy)
        ax.set_ylim(-.2,10)
        ax.set_xlim((18,81) if col==0 else (-11.5,21.5))
        ax.set_xticks(range(20,81,10) if col==0 else range(-10,21,5))
        ax.set_xlabel(['Modified CG (%)','Difference in modified CG (points)'][col],labelpad=7,color=navy)
        ax.tick_params(left=False,labelleft=False,labelsize=9.5,colors=grey)
        ax.grid(axis='x',color=light,lw=.7)
        ax.set_axisbelow(True)
        ax.spines['bottom'].set_color(light)
        ax.axhline(4.6,color='#a6b7c1',lw=.9)
        ax.axhspan(-.1,1,facecolor='#ecf3fa',zorder=-2)
        if col==1:ax.axvline(0,color='#8493a2',lw=1)
        h=[]
        for j,(key,clr) in enumerate(zip(items,colors)):
            h.append(Line2D([0],[0],color=clr,marker=['o','s'][j],lw=1.5,label=labels[j],markersize=5))
        ax.legend(handles=h,ncol=2,fontsize=9.0,loc='lower left',bbox_to_anchor=(-.018,1.03),
                  frameon=False,columnspacing=1.2,handlelength=1.5,handletextpad=.45,borderaxespad=0)
        for i,(profile,caption,source) in enumerate(PROFILES):
            y=coords[i]
            if col==0:
                fig.text(.024,ax.transData.transform((0,y))[1]/fig.bbox.height,source,va='center',fontsize=9.5,color=grey)
                fig.text(.068,ax.transData.transform((0,y))[1]/fig.bbox.height,caption,va='center',fontsize=10,color=navy,
                         fontweight='bold' if i==8 else 'normal')
            m=a[a.profile==profile].set_index('metric')
            for j,(key,clr) in enumerate(zip(items,colors)):
                val,low,high=m.loc[key,['mean','lo','hi']]
                height=y+(.17 if j==0 else -.17)
                ax.plot([low,high],[height]*2,color=clr,lw=1.65,solid_capstyle='round',zorder=3)
                ax.plot(val,height,marker=['o','s'][j],color=clr,markersize=5.3,linestyle='',zorder=5)
                dots=b.loc[b.profile==profile,key]
                if len(dots)>1:
                    for x,yoff in zip(dots,np.linspace(-.108,.108,len(dots))):
                        ax.plot(x,height+yoff,marker='o',mec=clr,mfc='white',mew=.75,markersize=2.9,linestyle='',zorder=6)
                if col==1 and i==8:
                    ax.text(high+.6,height,f'{val:+.1f}'.replace('-','−'),fontsize=9,color=clr,va='center',fontweight='bold')
    fig.text(.024,.129,'Each comparison uses the same CpGs across the lab and public profiles. Age, tissue preparation and assay vary across studies.',
             color=navy,fontsize=10)
    counts=read(OUT/'extended_levels.tsv').groupby('arm').n.agg(['min','max'])
    n={k:f'{v[0]:,}–{v[1]:,}' for k,v in zip(counts.index,counts.to_numpy())}
    fig.text(.024,.085,'Filled symbols show weighted means. Lines give 95% intervals from resampling chromosomes. Open circles show the four lab pools',
             color=grey,fontsize=9.55)
    fig.text(.024,.054,f'or two He mice per group. Laas has one preparation per age. Liu combines 96 nuclei. Each assignment includes {n["KR"]} KR and',
             color=grey,fontsize=9.55)
    fig.text(.024,.023,f'{n["Ac"]} Ac windows. Separate lab controls supplied the match. Only the lab cohorts compare genotypes.',
             color=grey,fontsize=9.55)
    for ext in ['pdf','svg','png']:
        fig.savefig(BASE/'figures'/f'normal_gap.{ext}',dpi=170,facecolor='white')
    plt.close(fig)
if __name__=='__main__':render(*build())
