# investigations/regulatory_dna/figure.py
"""Matched changes, individual observations, and sensitivity to balancing adult responses."""
from common import *
from graphics import *
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parent
T=ROOT/'results'
AUDIT=R/'reviews/match_audit'
PAIRS=['M1','M2','F1','F2']
KR='#673a8c'
AC='#107663'
ARMS=['case','other']
MODELS=[('covered','No adjustment'),('calibrated','Normal DNA + sequence'),
  ('normal','+ Other normal studies'),('control','+ Control chromatin'),
  ('ub','+ H2AK119ub change'),('active','+ ATAC change'),('full','+ Other marks¹')]


def number(v,sign=True):
    return (f'{v:+.2f}' if sign else f'{v:.1f}').replace('-','−')


def fetch():
    a=read(T/'gain_quadratic_main_effects.tsv.gz')
    levels=['total_P12_ctrl','total_adult_ctrl','total_P12_mut','total_adult_mut','total_adult','mc_adult','hmc_adult']
    z=a.query("mode=='core' and model=='calibrated' and arm in @ARMS and endpoint in @levels").copy()
    assert len(z)==14
    np.testing.assert_allclose(z.value,z[PAIRS].mean(1),atol=1.e-7)
    f=read(T/'gain_quadratic_main_support.tsv.gz')
    y=a.query("mode=='common' and arm=='difference' and endpoint=='total_adult'").copy()
    for i,r in y.iterrows():
        u=f[(f['mode']=='common')&(f.model==r.model)]
        assert len(u)==8 and u.status.eq('supported').all()
        y.at[i,'min_ess']=u[['ess_case','ess_control']].min().min()
    write(pd.concat([z,y]),T/'figure_groups.tsv')
    return z.set_index(['arm','endpoint']),y.set_index('model')


def check_pairs():
    # Rebuild both held-out changes per pair directly on the original DNA
    # panel. Each KR and Ac location contributes once in a given screen.
    x=pd.read_parquet(W/'retained/acquisition/full_panel.parquet',columns=['chrom','start','flag_both',
        'flag_ac_loss',*[f'gain{e}{a}' for e in '12' for a in '12'],*[f'total{j}' for j in range(16)]],use_threads=False)
    p=read(AUDIT/'pairs.tsv.gz').query("mode=='chemistry'").copy()
    b=read(AUDIT/'pair_assignments.tsv').query("mode=='chemistry'")
    parts=[]
    for screen,subset in p.groupby('screen'):
        f=10-int(str(screen)[1])
        h=subset.copy()
        v=x.iloc[h.KR];u=x.iloc[h.Ac]
        assert u.index.is_unique and v.index.is_unique and not u.index.intersection(v.index).size
        assert v['gain'+str(screen)].all() and u['gain'+str(screen)].all()
        assert (v.flag_both&~v.flag_ac_loss).all() and (u.flag_ac_loss&~u.flag_both).all()
        assert np.array_equal(v.chrom,u.chrom) and (abs(v.start.values-u.start.values)>=1000).all()
        h['chrom']=v.chrom.to_numpy()
        for tag,k in [('KR',v),('Ac',u)]:
            h[tag+'_start']=k.start.values
            for j,k0 in zip([f,f+2],['F','M']):
                h[tag+'_'+k0]=(k['total'+str(j+4)]-k['total'+str(j)]).values
            h[tag+'_average']=h[[tag+'_F',tag+'_M']].mean(1)
        left=h[['KR_F','KR_M']].values
        right=h[['Ac_F','Ac_M']].values
        r=b[b.screen==screen].set_index('measure')
        for cut in [0,5]:
            for name,sign in [('expected',1),('reverse',-1)]:
                joint=((left*sign< -cut-1.e-6)&(right*sign>cut+1.e-6)).all(1)
                order=((left-right)*sign< -cut-1.e-6).all(1)
                for suffix,flag in [('joint',joint),('order',order)]:
                    field=f'rate_both_{name}_{cut}_{suffix}'
                    assert flag.sum()==r.at[field,'events'],(screen,field,flag.sum(),r.at[field,'events'])
                    h[field]=flag
        parts.append(h)
        print('paired',screen,len(h),h.rate_both_expected_0_joint.sum(),h.rate_both_reverse_0_joint.sum(),flush=True)
    result=pd.concat(parts,ignore_index=True)
    write(result,T/'figure_individual_pairs.tsv.gz',float_format='%.9g')
    return result[result.screen==11]


def dot(ax,x,row,c):
    ax.hlines(row.value,x-.09,x+.09,color=c,lw=1.4)
    for j,label in enumerate(PAIRS):
        ax.scatter(x+np.linspace(-.064,.064,4)[j],row[label],marker='o' if j<2 else 's',
                   color=c,s=33,edgecolor='white',lw=.5,zorder=4)


def trajectory(ax,x,arm,letter,name):
    panel(ax,letter,name)
    reference(ax)
    for gt,c,off in [('ctrl',WT,-.115),('mut',KO,.115)]:
        points=[]
        for i,age in enumerate(['P12','adult']):
            k=i+off
            value=x.loc[arm,'total_'+age+'_'+gt]
            points.append(value.value)
            dot(ax,k,value,c)
            below=gt=='mut' if i==0 or arm=='case' else gt=='ctrl'
            y=value[PAIRS].min()-2. if below else value[PAIRS].max()+2.
            if i==1 and arm=='other' and gt=='ctrl':
                ax.text(k-.045,value[PAIRS].max()+2.1,number(value.value,False),color=c,fontweight='bold',ha='center',va='bottom')
            else:
                ax.text(k,y,number(value.value,False),color=c,fontweight='bold',ha='center',va='top' if below else 'bottom')
        ax.plot([off,1+off],points,color=c,lw=1.55)
    ax.set(xlim=(-.35,1.35),ylim=(20,79),xticks=[0,1],xticklabels=['P12','Adult'],yticks=range(20,80,10))
    if arm=='case':
        ax.set_ylabel('Total modified CG (%)')
        points_legend(ax,[('Control',WT),('Bap1 mutant',KO)],'upper left')


def chemistry(ax,x):
    panel(ax,'C','Opposite 5mCG responses')
    zero(ax);reference(ax)
    for i,t in enumerate(['total','mc','hmc']):
        for arm,c,off in [('case',KR,-.14),('other',AC,.14)]:
            if t=='hmc':off*=1.26
            row=x.loc[arm,t+'_adult']
            dot(ax,i+off,row,c)
            if t=='hmc' and arm=='other':
                ax.text(i+off,.43,number(row.value),va='bottom',ha='center',color=c,fontweight='bold',fontsize=9)
            elif row.value<0:
                ax.text(i+off,row[PAIRS].min()-.69,number(row.value),va='top',ha='center',color=c,fontweight='bold',fontsize=9)
            else:ax.text(i+off,row[PAIRS].max()+.46,number(row.value),va='bottom',ha='center',color=c,fontweight='bold',fontsize=9)
    ax.set(xlim=(-.45,2.57),ylim=(-12.2,11),xticks=range(3),xticklabels=['Total','5mCG','5hmCG'],
       yticks=range(-10,11,5),ylabel='Adult mutant − control (points)')


def distribution(ax,data):
    panel(ax,'D','How often do both signs recur?')
    yes=data.rate_both_expected_0_joint
    rev=data.rate_both_reverse_0_joint
    assert not np.any(yes&rev) and len(data)==2433
    for sel,c,tag in [(~(yes|rev),'#afbecb','Other'),(yes,'#157665','Both predicted signs'),(rev,'#c44932','Both reversed')]:
        ax.scatter(data.KR_average[sel],data.Ac_average[sel],s=8,alpha=.68,color=c,lw=0,marker='o',
              label=f'{tag}   {sel.sum():,}',zorder=3)
    ax.axvline(0,color=SOFT,lw=.9)
    ax.axhline(0,color=SOFT,lw=.9)
    x0=np.floor(data.KR_average.min()/10)*10
    x1=np.ceil(data.KR_average.max()/10)*10
    y0=np.floor(data.Ac_average.min()/10)*10
    y1=np.ceil(data.Ac_average.max()/10)*10
    ax.set(xlim=(x0-3,x1+3),ylim=(y0-3,y1+3),
           xlabel='Higher H3K4me3 and RING1B (points)',ylabel='Lower H3K27ac (points)')
    ax.legend(loc='lower left',fontsize=8,markerscale=1.75,handlelength=1.,facecolor='white',frameon=True,
              framealpha=.94,edgecolor='none')


def balance(ax,y):
    panel(ax,'E','The difference narrows with further matching')
    ax.axvline(0,color=SOFT,lw=.8,ls='--')
    for i,(model,label) in enumerate(MODELS):
        q=y.loc[model]
        ax.hlines(i,q.lo,q.hi,color=WT,lw=2)
        ax.scatter(q.value,i,c=WT,s=37,edgecolor='white',lw=.75,zorder=3)
        ax.text(3.7,i,number(q.value),ha='right',va='center',color=INK,fontsize=9,fontweight='bold')
        ax.text(7.6,i,f'{q.min_ess:,.0f}',ha='right',va='center',color=SOFT,fontsize=9)
    ax.set(xlim=(-19.8,8.15),ylim=(6.66,-1.3),yticks=range(len(MODELS)),yticklabels=[t for k,t in MODELS],
           xticks=[-18,-15,-12,-9,-6,-3,0],xlabel='First group − second group in adult genotype effect (points)')
    ax.text(3.7,-.97,'Effect',ha='right',va='center',fontsize=8,color=SOFT)
    ax.text(7.6,-.97,'Min. ESS',ha='right',va='center',fontsize=8,color=SOFT)
    ax.set_axisbelow(True);ax.grid(axis='y',color=GRID,lw=.5)


def draw():
    x,y=fetch()
    pairs=check_pairs()
    fig=plt.figure(figsize=(13.,9.1))
    row1=fig.add_gridspec(1,3,left=.072,right=.977,top=.852,bottom=.588,wspace=.32)
    row2=fig.add_gridspec(1,2,left=.072,right=.977,top=.465,bottom=.192,wspace=.49)
    fig.text(.028,.963,'Similar normal CG levels, opposite responses to Bap1 loss',fontsize=17.5,fontweight='bold',color=INK)
    fig.text(.028,.927,'Cerebellar evoC    •    Four pools per age and genotype    •    500 bp regions normally gaining ≥20 points of modified CG',fontsize=10.5,color=SOFT)
    trajectory(fig.add_subplot(row1[0,0]),x,'case','A','Higher H3K4me3 and RING1B')
    trajectory(fig.add_subplot(row1[0,1]),x,'other','B','Lower H3K27ac')
    chemistry(fig.add_subplot(row1[0,2]),x)
    fig.legend(handles=[Line2D([0],[0],ls='none',marker='o',color=KR,label='Group A'),
                        Line2D([0],[0],ls='none',marker='o',color=AC,label='Group B')],
              loc='center right',bbox_to_anchor=(.966,.895),ncol=2,handletextpad=.32)
    distribution(fig.add_subplot(row2[0,0]),pairs)
    balance(fig.add_subplot(row2[0,1]),y)
    lines=['A–C use separate controls to match normal DNA levels at two ages. Circles show male pools and squares female pools. Ages represent different mice.',
        'D shows 2,433 one-to-one pairs in the first screen. Axes are the mean of two held-out adult genotype effects. Color requires both signs in both sexes.',
        'E uses a shared coverage set and 95% chromosome intervals. ESS is the smallest effective group size. Matching changes the contribution of individual windows.',
        '¹ Other marks include H3K27me3, H3K27me1, H3K36me2 and H2A.Z. Matching changes measured in the mutant cannot establish mediation.']
    for j,label in enumerate(lines):fig.text(.028,.097-.023*j,label,fontsize=9,color=SOFT)
    save(fig,ROOT/'figures'/'matched')


if __name__=='__main__':draw()
