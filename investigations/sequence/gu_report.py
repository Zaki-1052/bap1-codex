# investigations/sequence/gu_report.py
"""Summarize the original 16 libraries, keeping technical sites separate from genomic sites."""
from common import *
from graphics import *

ROOT=Path(__file__).resolve().parent
TAB=ROOT/'results'
FIG=ROOT/'figures'
ORDER=['WT','3a1KO','3a2KO','3a1dN']
TAG=['WT','Dnmt3a1\nknockout','Dnmt3a2\nknockout','N-terminal\ndeletion']
MATERIAL=['cortex','neurons']
NAMES=['Whole cortex','Sorted neuronal nuclei']
PAL=['#2b6a90','#ac4b25']


def table():
    a=read(TAB/'gu_spike_final.tsv')
    f=read(TAB/'gu_spike_slopes_final.tsv')
    g=read(TAB/'genomic_strands_complete.tsv.gz')
    keys=['run','material','genotype','rep']
    x=a.query("name=='plasmid_puc19c' and cg==1 and method=='main'").copy()
    z=a.query("name=='phage_lambda' and cg==1 and method=='main'")
    x=x.merge(z[keys+['opportunities','kept','fraction']].rename(columns={k:'lambda_'+k for k in ['opportunities','kept','fraction']}),
             on=keys,validate='one_to_one')
    x['pUC19_percent']=100*x.fraction
    h=f.query("weight=='within_dyads' and model=='oxidation' and feature=='TM' and material!='Ferguson'")
    h=h.rename(columns={'n':'pUC19_n','value':'pUC19_slope'})
    h['rep']=h.rep.astype(int)
    x=x.merge(h[keys+['pUC19_slope','pUC19_n']],on=keys,validate='one_to_one')
    for name in ['marginal_TM','gap','shifted_negative']:
        stats=g[(g.rule=='either')&(g.quantity==name)]
        s=stats[keys+['value','lo','hi']+(['dyads','strong','higher','lower','ties'] if name=='gap' else [])]
        x=x.merge(s.rename(columns={h:name+('_'+h if h!='value' else '') for h in ['value','lo','hi']}),on=keys,validate='one_to_one')
    assert len(x)==16 and x.groupby(['genotype','material']).size().eq(2).all()
    assert x.strong.eq(x.higher+x.lower+x.ties).all()
    np.testing.assert_allclose(x.kept/x.opportunities,x.fraction,atol=1.e-10)
    # Independent direct dyad slope on each run's technical control.
    q=read(TAB/'gu_positive_final.tsv.gz')
    for row in x.itertuples():
        k=q[q.run==row.run]
        assert k.kept.sum()==row.kept and k.opportunities.sum()==row.opportunities
        p=k.pivot(index='dyad',columns='reverse',values=['kept','opportunities','TM']).dropna()
        assert len(p)==row.pUC19_n
        gap=(p.kept/p.opportunities)@np.array([100.,-100.])
        c=p.TM@np.array([1.,-1.])
        np.testing.assert_allclose(row.pUC19_slope,np.cov(gap,c)[0,1]/np.var(c,ddof=1),atol=1.e-7)
    write(x,TAB/'gu_display.tsv')
    print(x.groupby('material')[['opportunities','kept','fragments','lambda_kept','lambda_opportunities','dyads','strong']].sum().T)
    print(x.groupby('material')[['pUC19_percent','pUC19_slope','gap','marginal_TM','shifted_negative','dyads','strong']].agg(['min','mean','max']).T)
    print(g.query("quantity=='marginal_TM'").groupby(['rule','material']).value.agg(['min','mean','max']).round(3))
    print(a.query("method=='remove_hot' and name=='plasmid_puc19c' and cg==1").groupby('material').fraction.mean())
    return x


def plot(t):
    fig,ax=plt.subplots(1,3,figsize=(12.7,4.95))
    fig.subplots_adjust(left=.075,right=.984,bottom=.258,top=.75,wspace=.30)
    fields=['pUC19_percent','pUC19_slope','marginal_TM']
    titles=['A   Methylated control','B   Control DNA','C   Mouse genomic DNA']
    for j,(field,title) in enumerate(zip(fields,titles)):
        a=ax[j]
        a.set_title(title,loc='left')
        reference(a)
        if j>0:zero(a)
        for i,k in enumerate(ORDER):
            for m,group in enumerate(MATERIAL):
                u=t[(t.material==group)&(t.genotype==k)].sort_values('rep')
                assert u.rep.tolist()==[1,2]
                xx=i+(m-.5)*.35+np.array([-.048,.048])
                a.scatter(xx,u[field],color=PAL[m],s=50,edgecolors='white',lw=.7,zorder=5)
                if j==2:
                    a.vlines(xx,u[field+'_lo'],u[field+'_hi'],color=PAL[m],lw=1.5,zorder=4)
        a.set_xticks(range(4),TAG,fontsize=8.6)
        a.set_xlim(-.52,3.52)
        if j==0:
            a.set_ylabel('pUC19 CG retaining C (%)')
            a.set_ylim(65,103)
            a.set_yticks(range(70,101,5))
        else:
            a.set_ylabel('Strand difference per TET score SD (points)')
            a.set_ylim(-4,28)
            a.set_yticks([0,5,10,15,20,25])
    fig.text(.024,.943,'The two cortical series differ in both the methylated control and genomic DNA',
             fontsize=16.1,color=INK,fontweight='bold')
    fig.text(.024,.876,'Gu et al.  •  P21 mouse EM-seq  •  Two samples per genotype and series',fontsize=10,color=SOFT)
    handles=[Line2D([0],[0],marker='o',ls='none',color=p,ms=6,label=g) for p,g in zip(PAL,NAMES)]
    fig.legend(handles=handles,loc='upper right',bbox_to_anchor=(.988,.921),ncol=2,fontsize=9.5)
    fig.text(.024,.102,'A and B use four separated blocks totaling 32 million read pairs per sample, with 94–173 paired pUC19 CpGs per library in B.',fontsize=9.2,color=SOFT)
    fig.text(.024,.062,'B and C compare the two strands of each measured CpG. A positive slope means higher apparent modification on the side favored in an external TET assay.',fontsize=9.2,color=SOFT)
    fig.text(.024,.022,'C uses the first 8 million pairs per sample, with 95% chromosome intervals. The two materials can differ in cell composition and library preparation.',fontsize=9.2,color=SOFT)
    save(fig,FIG/'gu_controls')


if __name__=='__main__':plot(table())
