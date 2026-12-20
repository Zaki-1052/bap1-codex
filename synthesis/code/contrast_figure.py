# synthesis/code/contrast_figure.py
"""Display the same normal acetylation ranking at the scale of genes and positions."""
from figures import (LINK,ROOT,INK,TEXT,SLATE,TEAL,BLUE,PINK,GRID,LINE,RUST,POOL,
                     PATHS,SRC,get,table,note,rule,yaxis,value,finished)
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import t

def sources():
    sample=get(ROOT/'investigations/acquisition/results/libraries.tsv').sort_values('offset')
    records=get(LINK/'fifth_samples.tsv.gz')
    records=records.query("local=='ac20' and gene_rank=='ac20' and fifth in [1,5]")
    assert set(records.sample_id)==set(sample.sample_id)
    data=records.pivot(index=['fifth','quantity'],columns='sample_id',values='mean')[sample.sample_id]
    # 8 adult pool measurements, four per genotype.
    adult=data.to_numpy()[:,8:]
    period=pd.DataFrame(adult,index=data.index,columns=['C_'+k for k in POOL]+['M_'+k for k in POOL])
    series={'between':period.loc[(5,'all_H')]-period.loc[(1,'all_H')],
            'within_top':period.loc[(5,'difference_H')]}
    out=[]
    for label,val in series.items():
        delta=val.iloc[4:].to_numpy()-val.iloc[:4].to_numpy()
        out.append(dict(group=label,**val.to_dict(),ctrl=val.iloc[:4].mean(),mut=val.iloc[4:].mean(),
                        delta=delta.mean()))
    a=table(pd.DataFrame(out),'contrast_levels')
    y=get(LINK/'scale_fifths.tsv')
    b=y.query("gene_rank=='ac20' and local=='ac20' and mass=='equal' and mark=='H' and stage=='adult' and fifth>0").sort_values('fifth')
    assert len(b)==5 and b.genes.sum()==2922 and b.positive.sum()==1613
    np.testing.assert_allclose(b['mean'].iloc[-1],a.delta.iloc[-1])
    table(b,'contrast_fifths')
    out=[]
    for mark in ['T','H','F']:
        for side in ['low','high']:
            row=period.loc[(5,side+'_'+mark)]
            delta=row.iloc[4:].to_numpy()-row.iloc[:4].to_numpy()
            error=delta.std(ddof=1)/2*t.ppf(.975,3)
            out.append(dict(mark=mark,side=side,ctrl=row.iloc[:4].mean(),mut=row.iloc[4:].mean(),
                            effect=delta.mean(),lo=delta.mean()-error,hi=delta.mean()+error,
                            **dict(zip(POOL,delta,strict=True))))
    c=table(pd.DataFrame(out),'contrast_high')
    terms=get(LINK/'scale_fifths_terms.tsv')
    d=terms.query("gene_rank=='ac20' and local=='ac20' and mass=='equal' and fifth==5").iloc[0]
    np.testing.assert_allclose(d.amount+d.composition,a.delta.iloc[-1],atol=1e-9)
    table(pd.DataFrame([d]),'contrast_terms')
    return a,b,c,d

def figure():
    a,b,c,d=sources()
    f=plt.figure(figsize=(12.5,8.7))
    note(f,.04,.956,'Bap1 loss narrows the 5hmCG gap between genes',18.8,'bold')
    note(f,.04,.911,'Inside the most acetylated genes, the gap between positions widens. Both comparisons use normal P20 granule H3K27ac.',10.9,col=TEXT)
    rule(f,.879)
    note(f,.041,.838,'A    Two ways to group the same DNA',12.5,'bold')
    note(f,.041,.800,'5hmCG among all CGs, high minus low acetylation',10.1,col=TEXT)
    z=f.add_axes([.098,.538,.334,.219])
    yaxis(z,[0.,20.],[0,5,10,15,20],'5hmCG gap (points)')
    z.set_xlim(-.34,1.34);z.set_xticks([0,1],['Adult control','Adult mutant'])
    for i,r in a.iterrows():
        v=r[['ctrl','mut']].to_numpy(float)
        col=[INK,TEAL][i]
        z.plot([0,1],v,marker=['o','s'][i],color=col,ms=7,mec='white',mew=.7,lw=1.8,zorder=3)
        for j,label in enumerate(['C','M']):
            x=j+np.array([-.115,-.065,.065,.115])
            z.scatter(x,r[[label+'_'+q for q in POOL]].to_numpy(float),s=16,fc='white',ec=col,lw=1.,zorder=2)
            z.annotate(f'{v[j]:.2f}',(j,v[j]),xytext=(0,7 if i==0 else -8),textcoords='offset points',
                       ha='center',va='bottom' if i==0 else 'top',weight='bold',color=col,fontsize=9.7)
        z.text(.5,v.mean()+[2.,-2.4][i],value(r.delta)+' points',ha='center',va='center',
               color=col,fontsize=10.5,weight='bold',bbox=dict(fc='white',ec='none',pad=.7))
    note(f,.055,.457,'●  Between genes, 584 in each extreme fifth',10.2,'bold',INK)
    note(f,.055,.424,'■  Within the 584 genes in the highest fifth',10.2,'bold',TEAL)
    note(f,.528,.838,'B    Where does the local gap widen?',12.5,'bold')
    note(f,.528,.800,'Mutant minus control, within-gene 5hmCG gap',10.1,col=TEXT)
    z=f.add_axes([.582,.538,.366,.219])
    yaxis(z,[-.5,2.55],[-.5,0,.5,1,1.5,2.],'Change (points)')
    z.set_xlim(.46,5.54)
    z.set_xticks(range(1,6),['Lowest','2','3','4','Highest'])
    for j,r in b.iterrows():
        x=r.fifth
        y=r['mean']
        col=TEAL if x==5 else SLATE
        z.errorbar(x,y,yerr=[[y-r.pool_lo],[r.pool_hi-y]],color=col,fmt='s',ms=7,mec='white',mew=.6,lw=1.5,capsize=4,zorder=3)
        z.scatter(x+np.array([-.14,-.077,.077,.14]),r[POOL].to_numpy(float),s=18,fc='white',ec=col,lw=1.,zorder=2)
        z.annotate(value(y) if abs(y)>.005 else '<0.01',(x,r.pool_hi),xytext=(0,6),textcoords='offset points',ha='center',color=col,weight='bold',fontsize=9.9)
    note(f,.764,.456,'Fifths of mean H3K27ac across 2,922 genes',10.15,'bold',INK,ha='center')
    note(f,.764,.424,'584 or 585 genes per group',9.9,col=TEXT,ha='center')
    rule(f,.391)
    note(f,.041,.355,'C    In the highest fifth, the more acetylated parts lose less 5hmCG despite a larger fall in its share',12.4,'bold')
    x=[.05,.291,.451,.599,.788]
    for u,lab in zip(x,['Mutant − control (points)','Lower H3K27ac','Higher H3K27ac','High − low','Genes positive'],strict=True):
        note(f,u,.306,lab,10.35,'bold',TEXT)
    q=get(LINK/'scale_fifths.tsv').query("gene_rank=='ac20' and local=='ac20' and mass=='equal' and stage=='adult' and fifth==5").set_index('mark')
    for j,(k,label,col) in enumerate([('T','Total modified CG',BLUE),('H','5hmCG',INK),('F','5hmCG share',PINK)]):
        yy=.266-.040*j
        m=c[c.mark==k].set_index('side').effect
        change=m.high-m.low
        np.testing.assert_allclose(change,q.at[k,'mean'])
        for u,string in zip(x,[label,value(m.low),value(m.high),value(change),f"{int(q.at[k,'positive'])} / 584"],strict=True):
            note(f,u,yy,string,10.9,'bold' if u in [x[0],x[3]] else 'normal',col)
    rule(f,.154)
    note(f,.04,.126,'Each gene has at least six sampled 5 kb intervals. Compare its highest and lowest fifths of normal acetylation, weighting genes equally.',9.4,col=TEXT)
    note(f,.04,.095,'Open dots show individual DNA pools in A and four sex-by-batch contrasts in B. Bars give 95% t intervals across those four contrasts.',9.4,col=TEXT)
    note(f,.04,.064,'The share is 5hmCG / (5mCG + 5hmCG). In C, positive means a larger change at high than low positions by point estimate.',9.4,col=TEXT)
    note(f,.04,.033,'The top genes have larger local acetylation differences. The extra widening is uncertain among genes with comparable high and low signal.',9.4,col=TEXT)
    finished(f,'scale_contrast')
    (SRC/'contrast_sources.sha256').write_text(''.join(f'{v}  {k}\n' for k,v in sorted(PATHS.items())))

if __name__=='__main__':
    figure()
