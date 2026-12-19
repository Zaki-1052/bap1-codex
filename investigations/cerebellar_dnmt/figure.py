# investigations/cerebellar_dnmt/figure.py
"""A compact display of the regional effect and the direct orientation comparison."""
from study import *
from graphics import plt, mpl, WT, KO, INK, SOFT, GRID, HMC, save, Line2D

LEFT=['gain','gain_KR','gain_Aclow','gain_neither_noac','stable','loss']
NAMES=['Gain','Gain, KR','Gain, Aclow','Gain, none','Stable','Loss']
RIGHT=[('paired','gain','A','Gain'),('paired','stable','A','Stable'),
       ('paired','gain_minus_stable','A','Gain minus stable'),
       ('unit_pair','gain','A','One call per strand'),
       ('He','gain','A_centered','Normal T and mean shift'),
       ('motif','gain','A','Matched 8-mers'),
       ('He','gain','A21_centered','Shifted control, +21 bp')]


def source():
    e=read(OUT/'effects.tsv.gz')
    a=e.query("mode=='observed' and sample in @LIBS and group in @LEFT and metric=='T'").copy()
    assert len(a)==24
    b=read(OUT/'balanced_effects.tsv.gz')
    fit=b.query("method=='motif' and match=='gain'").rename(columns={'method':'mode'})[e.columns]
    tab=pd.concat([e,fit]).query("sample=='difference'").set_index(['mode','group','metric'])
    q=tab.loc[[x[:3] for x in RIGHT]].reset_index()
    assert len(q)==len(RIGHT)
    write(pd.concat([a.assign(panel='A'),q.assign(panel='B')]),OUT/'figure.tsv')
    return a.pivot(index='group',columns='sample',values='value').loc[LEFT,LIBS[:4]],q


def main():
    print('matplotlib',mpl.__version__)
    a,b=source()
    fig,(l,r)=plt.subplots(1,2,figsize=(10.8,4.55),gridspec_kw=dict(width_ratios=[1,1.03]))
    fig.subplots_adjust(left=.122,right=.93,top=.76,bottom=.215,wspace=.65)
    fig.text(.015,.957,'Whole cerebellum after neural Dnmt3a deletion',fontsize=14,weight='bold')
    fig.text(.015,.895,'10–11 weeks    •    Two floxed control and two Nestin-Cre deletion libraries    •    Regional groups from other animals',fontsize=9.5,color=SOFT)
    for ax in [l,r]:
        ax.set_axisbelow(True)
        ax.grid(axis='x',color=GRID,lw=.65)
        ax.spines.left.set_visible(False)
        ax.tick_params(axis='y',length=0,pad=6)
    l.set_title('A   Total modified CG by library',loc='left',pad=13)
    l.set(yticks=range(6),yticklabels=NAMES,ylim=(5.55,-1.28),xlim=(-1,76),
          xlabel='Protected C at CG sites (%)',xticks=range(0,71,10))
    handles=[]
    for j,(name,marker,color) in enumerate(zip(['Flox 1','Flox 2','Del 1','Del 2'],['o','^']*2,[WT,WT,KO,KO])):
        yy=np.arange(6)+[-.16,.05,-.05,.16][j]
        l.scatter(a.values[:,j],yy,color=color,marker=marker,s=42,edgecolor='white',linewidth=.5,zorder=3)
        handles.append(Line2D([],[],color=color,marker=marker,label=name,ls='none',ms=6))
    l.legend(handles=handles,loc='upper center',ncol=4,columnspacing=.8,handletextpad=.23,handlelength=.95,fontsize=8.4)
    l.axhline(3.5,color=GRID,lw=.65)
    r.set_title('B   Change in DNMT3A strand slope',loc='left',pad=13)
    r.axvline(0,color=SOFT,lw=.85)
    loc=[0,1,2,3.85,4.85,5.85,6.85]
    r.set(yticks=loc,yticklabels=[x[3] for x in RIGHT],ylim=(7.45,-1.27),xlim=(-10.5,2.1),
          xticks=[-10,-8,-6,-4,-2,0,2],xlabel='Deletion − control (points per score SD)')
    r.text(-10.3,-.85,'Both strands observed at each CpG',color=INK,fontsize=8.8,weight='bold')
    r.text(-10.3,3.05,'Checks in gain windows',color=HMC,fontsize=8.8,weight='bold')
    for j,row in b.iterrows():
        c=INK if j<3 else HMC
        r.hlines(loc[j],row.lo,row.hi,color=c,lw=1.55)
        r.scatter(row.value,loc[j],s=39,ec='white',linewidth=.5,color=c,zorder=4)
        r.text(2.35,loc[j],f'{row.value:+.2f}'.replace('-','−'),ha='left',va='center',color=c,fontsize=8.5)
    fig.text(.015,.064,'Averages over four P12-to-adult screens. In B, the paired gain comparison uses 247–439 paired CpGs per library and screen.',fontsize=8.7,color=SOFT)
    fig.text(.015,.022,'Bars show 95% intervals across chromosomes, holding the four libraries fixed. Centered and matched checks include single strands.',fontsize=8.7,color=SOFT)
    save(fig,HERE/'figures/gabel')


if __name__=='__main__':main()
