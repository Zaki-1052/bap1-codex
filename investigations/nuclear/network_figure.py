# investigations/nuclear/network_figure.py
"""Matched label recovery, replicate-level hub preference and uncertainty by reference set."""
from common import *
from graphics import *
from argparse import ArgumentParser
ROOT=Path(__file__).resolve().parent
TAB=ROOT/'results'
S=ROOT/'figures'
SETS=['enh_to_enh','lab_to_lab','gene_to_gene','strong_vs_NC_to_enh',
      'etv1_tx_loss_to_enh','etv1_tx_gain_to_enh','brd4_tx_loss_to_enh']
NAMES=['Enhancer windows with one another','Lab domains with one another',
       'Gene-dense windows with one another','Strong vs NC Etv1 contact groups',
       'Long genes lower in Etv1 KD','Long genes higher in Etv1 KD','Long genes lower in Brd4 KD']
G={'strong':'#a54233','weak':'#bc8a36','NC':'#4876a2'}
def plot(study):
    x=read(TAB/f'{study}_effects.tsv.gz')
    z=read(TAB/f'{study}_contrasts.tsv.gz').query("omit=='none' and scale=='balanced'")
    z['age']=z['sample'].str.split('_').str[0]
    z['condition']=z['sample'].str.split('_').str[1]
    d=read(TAB/'public_by_locus.tsv.gz')
    v=d[d['sample'].str.startswith('d14')].pivot(index='locus',columns='sample',values='balanced_oe_enh')
    q=read(TAB/'enh_loci.tsv.gz').set_index('locus')
    q['measured']=np.log2(v['d14_etv1KD_NovaXP_setA']/v['d14_ctrl_NovaXP_setA'])
    assert q.measured.notna().all()
    fig=plt.figure(figsize=(11.9,9))
    gs=fig.add_gridspec(2,2,height_ratios=[1,1.16],width_ratios=[1,1],hspace=.48,wspace=.34)
    a,b,c=fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,:])
    panel(a,'A','Etv1 response recovered from the maps')
    a.plot([-.5,.22],[-.5,.22],color=GRID,lw=1)
    for k,v in G.items():
        m=q[q.group.eq(k)]
        a.scatter(m.d14_log2KD,m.measured,s=17,c=v,edgecolor='white',lw=.35,label=k.capitalize()+'   '+str(len(m)),alpha=.88,zorder=3)
    zero(a);a.axvline(0,c=SOFT,lw=.6,ls='--')
    a.set_xlabel('Reported log₂ ratio, Etv1 KD / control')
    a.set_ylabel('Recalculated log₂ ratio')
    a.set_xlim(-.49,.21)
    a.set_ylim(-.49,.25)
    a.legend(loc='upper left',fontsize=8.8)
    panel(b,'B','Contact preference during development')
    p=z.query("contrast=='enh_to_enh' and metric=='preference'")
    for i,(age,k) in enumerate([('P13','Early'),('adult','Adult')]):
        for g,key in enumerate(['ctrl','mut']):
            t=p[p.age.eq(age)&p.condition.eq(key)]
            assert len(t)==3
            values=np.exp2(t.log2.to_numpy())
            groups_with_mean(b,3*i+g,values,COLORS[key],jit=.21,size=45)
        b.text(i*3+.5,-.18,k,ha='center',transform=b.get_xaxis_transform())
    b.axhline(1,c=SOFT,lw=.8,ls='--')
    b.set_ylim(.91,max(2.6,1.045*np.exp2(p.log2.max())))
    b.set_xlim(-.6,4.6)
    b.set_xticks([0,1,3,4],['Control','Mutant','Control','Mutant'])
    b.set_ylabel('Observed / expected trans contacts')
    reference(b)
    panel(c,'C',f'Bap1 mutant effect on trans preference at {study[3:]} kb')
    rows=np.array([7.6,6.6,5.6,4.2,2.55,1.55,.55])
    t=x.query("metric=='preference' and scale=='balanced'")
    for label,shift,color,text in [('early',.15,'#507493','P13'),('adult',-.15,'#993a54','Adult')]:
        pair=t[t.test==label].set_index('contrast').loc[SETS]
        c.errorbar(pair.percent,rows+shift,xerr=[pair.percent-pair.percent_lo,pair.percent_hi-pair.percent],fmt='o',
                   c=color,label=text,capsize=3,ms=4.6,lw=1.4,zorder=3)
    c.set_yticks(rows,NAMES,fontsize=9.5)
    c.set_xlabel('Mutant / control, percent change')
    c.axvline(0,ls=(0,(3,3)),lw=.9,c=SOFT)
    c.set_ylim(-.08,8.6)
    c.axhline(4.94,lw=.7,color=GRID);c.axhline(3.35,lw=.7,color=GRID)
    c.legend(loc='upper right',ncols=2)
    c.grid(axis='x',color=GRID,lw=.55)
    c.set_axisbelow(True)
    fig.subplots_adjust(left=.243,right=.96)
    fig.text(.015,.036,'A   Published and reprocessed interchromosomal contacts to 195 enhancer windows in the same Etv1 study, day 14 after labeling. NC is the author group label.',fontsize=8.9,color=SOFT)
    fig.text(.015,.012,'B–C   Conditional on the contact totals for each bin and partner chromosome. Points in B represent individual lab samples. C shows 95% model intervals, n = 3 + 3 per stage.',fontsize=8.9,color=SOFT)
    fig.text(.015,-.012,'C   The last four rows measure contact with the enhancer windows. RNA groups come from Zhao et al. (2026), using nuclear RNA for Etv1 and ribosome-associated RNA for Brd4.',fontsize=8.9,color=SOFT)
    save(fig,S/study)
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('study',choices=['lab100','lab25'])
    plot(ap.parse_args().study)
