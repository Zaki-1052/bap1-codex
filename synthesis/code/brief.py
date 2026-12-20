# synthesis/code/brief.py
"""Four printable US Letter pages. Charts remain vector objects with selectable labels."""
from pathlib import Path
import hashlib
from matplotlib.font_manager import FontProperties,findfont
import numpy as np
import pandas as pd
import pymupdf as pdf

BASE=Path(__file__).resolve().parents[2]
DIR=BASE/'synthesis'
SRC=DIR/'data'
LINK=BASE/'investigations/gene_contacts/results'
CONTACT=BASE/'reviews/synthesis_contacts/results'
W,H=612,792
INK=(.071,.184,.275)
MID=(.255,.347,.413)
TEAL=(.018,.401,.343)
BLUE=(.067,.346,.549)
PINK=(.549,.179,.37)
PALE=(.937,.966,.960)
RULE=(.797,.863,.881)
PAPER=(1.,1.,1.)
POOL=['F1','F2','M1','M2']
HASH={}
FONTS={}
for tag,family,weight in [('Regular','DejaVu Sans','normal'),('Bold','DejaVu Sans','bold'),
                          ('Title','DejaVu Serif','bold')]:
    font=findfont(FontProperties(family=family,weight=weight),fallback_to_default=False)
    FONTS[tag]=(str(font),pdf.Font(fontfile=str(font)))

def tab(path):
    HASH[path.relative_to(BASE).as_posix()]=hashlib.sha256(path.read_bytes()).hexdigest()
    return pd.read_table(path)

def length(msg,size,style):
    return FONTS[style][1].text_length(msg,fontsize=size)

def label(x,y,msg,size=10,style='Regular',color=INK,align='left',right=576):
    f,font=FONTS[style]
    assert all(font.has_glyph(ord(c)) for c in msg),msg
    wid=length(msg,size,style)
    x-=wid*{'left':0,'center':.5,'right':1}[align]
    assert x>=33 and y>16 and x+wid<=right+.1,(x,y,msg,x+wid,right)
    page.insert_text((x,y),msg,fontname=style,fontfile=f,fontsize=size,color=color)

def para(y,msg,sz=10.4,dy=14.9,left=38,right=574,col=INK,style='Regular'):
    line=''
    for w in msg.split():
        candidate=(line+' '+w).strip()
        if length(candidate,sz,style)>right-left:
            label(left,y,line,sz,style,col,right=right)
            line=w
            y+=dy
        else:
            line=candidate
    label(left,y,line,sz,style,col,right=right)
    return y

def rule(y,l=38,r=574,color=RULE,w=.74):
    page.draw_line((l,y),(r,y),color=color,width=w)

def dot(x,y,c,r=3,full=True):
    page.draw_circle((x,y),r,color=c,fill=c if full else PAPER,width=.85)

def tag(x,y,msg,col=TEAL):
    label(x,y,msg,8.4,'Bold',col)

def heading(y,txt):
    label(38,y,txt,12.5,'Bold',INK)

def start(doc,n,section,title):
    global page
    page=doc.new_page(width=W,height=H)
    tag(38,33,'FERGUSON LAB    /    NEURONAL DEVELOPMENT')
    label(574,33,section.upper(),8.4,'Bold',MID,'right')
    rule(44,color=TEAL,w=1.25)
    label(38,78,title,19.3,'Title')
    rule(742)
    label(38,761,'Private lab meeting brief     ·     20 December 2026     ·     Phase 2',8.35,'Regular',MID)
    label(574,761,f'{n}  /  4',8.7,'Bold',TEAL,'right')

def foot(txt):
    label(38,727,txt,8.25,'Bold',TEAL)

def number(x,p=2):
    return f'{float(x):+.{p}f}'.replace('-','−')

def row(y,values,ends,head=False):
    if head:
        page.draw_rect((38,y-14,574,y+6),color=None,fill=PALE)
    else:
        rule(y+6)
    for i,(x,s) in enumerate(zip(ends,values,strict=True)):
        label(x,y,s,8.6 if head else 10.,'Bold' if head or i==0 else 'Regular',
              TEAL if head else INK,'right' if i else 'left',right=ends[1]-43 if not i else 574)

def dna(doc):
    start(doc,1,'DNA at two scales','Where active genes lose 5hmCG')
    end=para(105,'Adult Bap1 mutants lose more 5hmCG at genes with high normal H3K27ac than at genes with little H3K27ac. Within those high-ranked genes, the most acetylated regions lose the least 5hmCG in a comparison of the two extreme fifths.',11.3,15.8)
    assert end<148,end
    heading(168,'The same DNA viewed at two scales')
    label(38,186,'Adult 5hmCG gap in percentage points, higher minus lower H3K27ac in a normal P20 reference',9.45,color=MID)
    orth=tab(LINK/'chemistry_check.tsv').query("panel=='random' and minimum==1 and weight=='paired_genes' and group=='top' and ranking=='ac20'").set_index('measure')
    assert orth.genes.eq(147).all() and (orth.high_sites+orth.low_sites).eq(621).all()
    np.testing.assert_allclose(orth.loc[['EM','evoC'],'gap'],[5.63,6.65],atol=.005)
    a=tab(SRC/'contrast_levels.tsv').set_index('group')
    def xx(v):
        return 199+14*v
    for tick in [0,5,10,15,20]:
        page.draw_line((xx(tick),206),(xx(tick),302),color=RULE,width=.65)
        label(xx(tick),316,str(tick),8.8,color=MID,align='center')
    for y,k,name,desc in [(228,'between','Between genes','584 per extreme fifth'),
                          (280,'within_top','Within the top genes','2,441 bins per fifth')]:
        v=a.loc[k]
        label(38,y-2,name,10,'Bold')
        label(38,y+12,desc,9,color=MID)
        rule(y,min(xx(v.ctrl),xx(v.mut)),max(xx(v.ctrl),xx(v.mut)),MID,1.45)
        for j,term,color in [(0,'ctrl',BLUE),(1,'mut',PINK)]:
            cx=xx(v[term])
            dot(cx,y,color,3.7)
            values=v[[['C_','M_'][j]+r for r in POOL]].to_numpy(float)
            for i,val in enumerate(values):
                dot(xx(val),y+[-12,-7,7,12][i],color,1.6,False)
            left=v[term]<v[['ctrl','mut']].max()
            label(cx+(-8.5 if left else 8.5),y+3,f'{v[term]:.2f}',9.2,'Bold',color,'right' if left else 'left')
        label(567,y+3,number(v.delta),11.7,'Bold',INK,'right')
    dot(42,332,BLUE);label(51,335,'Control',9.4,'Bold',BLUE)
    dot(110,332,PINK);label(119,335,'Mutant',9.4,'Bold',PINK)
    label(188,335,'Open circles show the individual DNA pools. Large dots give the means.',9.1,color=MID)
    rule(348)
    heading(372,'Why the local difference widens')
    end=para(393,'In the top 584 genes, the more acetylated positions gain modified CG, partly offsetting a larger fall in its 5hmCG share. On 621 shared CpGs in 147 of these genes, the high-minus-low change in total is +5.63 points by EM-seq and +6.65 by evoC.')
    assert end<437,end
    b=tab(SRC/'contrast_high.tsv').set_index(['mark','side'])
    q=tab(SRC/'contrast_fifths.tsv')
    q=q[q.fifth==5].iloc[0]
    cols=[45,309,443,564]
    row(454,['Mutant − control, 584 genes (points)','Lower H3K27ac','Higher H3K27ac','High − low'],cols,True)
    for i,(key,name) in enumerate([('T','Total modified CG'),('H','5hmCG among all CGs'),('F','5hmCG share')]):
        lo=b.loc[(key,'low'),'effect'];hi=b.loc[(key,'high'),'effect']
        row(476+i*22,[name,number(lo),number(hi),number(hi-lo)],cols)
    np.testing.assert_allclose(a.at['within_top','delta'],q['mean'])
    end=para(548,'The high-minus-low 5hmCG difference increased in 447/584 genes by point estimate and in 360/584 in both adult batches. The mean widening was 1.79 points [1.55, 2.03 across pools], versus −0.007 points in the other 2,338 genes. Matching the local H3K27ac levels leaves few comparable genes and little evidence of an extra effect of being in the top group.',9.9,13.8)
    assert end<611,end
    rule(614)
    tag(38,632,'HOW TO READ THE MEASUREMENTS')
    end=para(650,'Zhao et al. supplied the normal granule-cell acetylation reference. I ranked 62,567 eligible 5 kb intervals in 2,922 genes. The Ferguson Lab DNA comes from mouse Math1-Cre cerebellum enriched for granule nuclei, four pools of three mice per genotype per age. The 5hmCG share is 5hmCG / (5mCG + 5hmCG). Total also includes rare modified calls of unknown type.',9.6,13.6,col=MID)
    assert end<710,end
    foot('Study and methods    /    investigations/gene_contacts/scale.md      ·      Explore    /    synthesis/genes.html')

def sites(doc):
    start(doc,2,'Chromatin and DNA','What a gain in H2AK119ub predicts')
    end=para(105,'Total modified CG rises at 5,466/16,471 adult H2AK119ub gain peaks versus 2,219/19,085 below cutoff (q < .05, odds ratio 3.78 [3.38, 4.22]). The center and the surrounding DNA can change in opposite directions.',11.2,15.8)
    assert end<147,end
    heading(168,'A full histone peak and the rest of the same gene')
    end=para(188,'I compared 2,351 nonoverlapping protein-coding genes with at least ten covered CGs inside full gain peaks and ten elsewhere. Both parts gain 5mCG. The 5hmCG estimates go in opposite directions.',10.2,14.4)
    assert end<225,end
    cols=[45,316,423,562]
    row(245,['Adult change, points','In gain peaks','Rest of gene','Inside − rest'],cols,True)
    z=tab(BASE/'reviews/synthesis_gene_check/results/development.tsv')
    z=z[(z.test=='all')&(z.stage=='adult')]
    for i,(k,title) in enumerate([('T','Total modified CG'),('M','5mCG'),('H','5hmCG')]):
        vals=z[z.metric==k].set_index('where')['mean']
        np.testing.assert_allclose(vals.inside-vals.rest,vals.difference,atol=1e-8)
        row(267+i*22,[title]+[number(vals[j]) for j in ['inside','rest','difference']],cols)
    end=para(338,'The 5hmCG gap grows by 1.71 points [1.48, 1.94 across pools] from P12 to adulthood. The change outside the peaks accounts for most of the increase. Comparing only CGs in ATAC peaks shrinks the adult gap from 2.09 to 0.12 points in the same 645 eligible genes. Different starting chemistry and site selection matter.',10.,14.)
    assert end<400,end
    rule(407)
    heading(433,'Two different outcomes despite similar ubiquitin gain')
    end=para(452,'For this separate comparison I matched sites on normal DNA maturation and relative H2AK119ub increase. One group gains H3K4me3 and RING1B. The other loses H3K27ac. The biggest difference lies at the center.',10.25,14.1)
    assert end<496,end
    a=tab(SRC/'position.tsv').query("panel=='A'")
    tag(38,513,'ADULT CHANGE IN TOTAL MODIFIED CG, POINTS')
    dot(338,510,PINK);label(346,513,'H3K4me3 + RING1B rise',8.55,'Bold',PINK)
    dot(474,510,TEAL);label(482,513,'H3K27ac falls',8.55,'Bold',TEAL)
    def xpos(x):
        return 352+20.*x
    for v in [-10,-5,0,5,10]:
        x=xpos(v)
        page.draw_line((x,530),(x,632),color=MID if v==0 else RULE,width=.75)
        label(x,644,str(v).replace('-','−'),8.5,color=MID,align='center')
    for j,(name,region) in enumerate([('Center, 500 bp','core'),('1–2 kb out','mid'),('3–12.5 kb out','outer')]):
        yc=546+35*j
        label(38,yc+3,name,9.25,'Bold')
        for arm,col,off in [('KR',PINK,-6),('Ac',TEAL,6)]:
            d=a[(a.comparison==arm)&(a.zone==region)].iloc[0]
            y=yc+off
            rule(y,xpos(d.lo),xpos(d.hi),col,1.5)
            dot(xpos(d.effect),y,col,3.05)
            label(xpos(d.hi)+6,y+3,number(d.effect),8.7,'Bold',col)
    end=para(664,'Bars show nominal 95% intervals from omitting chromosomes. The groups contain 761 and 2,733 distinct centers across assignments. Even where the center falls by 7.52 points, the 25 kb average rises by 0.27. The marker groups are selected after deletion. They cannot establish which factor acted first.',9.65,13.5,col=MID)
    assert end<708,end
    foot('Evidence    /    investigations/discordance/chemistry.md     ·     cores.md     ·     reviews/synthesis_gene_check/')

def contacts(doc):
    start(doc,3,'Genome organization','What physical contacts add')
    end=para(105,'The 5hmCG share tracks the gene even where Hi-C favors a different partner. Separately, the strongest H3K27me3 regions lose preferential contacts with one another across long distances. The second change is visible in young animals.',11.,15.4)
    assert end<147,end
    heading(167,'When the more frequent contact is in another gene')
    end=para(187,'From a 5 kb position I compared the adult DNA response to two positions at equal genomic distances, one in the same gene and one in another gene. At 14,300 comparisons in 449 genes, the other gene has more than 1.5 times the contact score in both genotypes at both ages. Each score averages three Hi-C libraries.',10.1,14.3)
    assert end<239,end
    data=tab(LINK/'mutant_response.tsv')
    test=data[(data.condition=='other_1.5')&data.group.eq('all_four')]
    assert test.genes.eq(449).all() and test.rows.eq(14300).all()
    cols=[45,293,421,561]
    row(263,['Adult rank correlation','Same gene','Other gene','Same − other'],cols,True)
    for i,(k,name) in enumerate([('F','5hmCG share change'),('T','Total modified CG')]):
        vals=test[test.target==k].set_index('stat').value
        row(285+22*i,[name,f'{vals.rho_same:.3f}',f'{vals.rho_other:.3f}',number(vals.rho_gap,3)],cols)
    end=para(336,'The difference between these advantages is +0.299 [0.197, 0.401 over chromosomes]. The individual prediction is modest. The closer match is in the same gene 53.3% of the time for share and 47.4% for total, weighting genes equally. Normal RNA and acetylation explain much of the pattern in a separate control-based comparison.',10.,14.)
    assert end<389,end
    rule(396)
    heading(419,'Distant contact preference at strongly repressed loci')
    end=para(439,'I selected 430 windows by adult control H3K27me3 alone. Preference compares contacts among these sites with the count expected from each site’s total contacts at that range. Each circle is one Hi-C library.',10.05,14.)
    assert end<478,end
    x=lambda u:194+51*u
    tag(38,496,'OBSERVED / EXPECTED')
    dot(337,493,BLUE);label(345,496,'Control',8.6,'Bold',BLUE)
    dot(398,493,PINK);label(406,496,'Mutant',8.6,'Bold',PINK)
    label(567,496,'Change',8.6,'Bold',MID,'right')
    a=tab(CONTACT/'by_library.tsv')
    a=a[(a.panel=='hub')&(a.scheme=='balanced')&(a.omit=='none')]
    ref=tab(CONTACT/'preference.tsv')
    for v in range(7):
        page.draw_line((x(v),508),(x(v),612),color=RULE if v!=1 else MID,width=.72)
        label(x(v),626,str(v),8.5,color=MID,align='center')
    keep=[]
    for j,(band,age) in enumerate([('long','P13'),('long','adult'),('trans','P13'),('trans','adult')]):
        y=520+26*j
        subset=a[(a.age==age)&(a.band==band)]
        match=ref[(ref.panel=='hub')&(ref.band==band)&(ref.comparison==age)].iloc[0]
        label(38,y+3,('≥3 Mb, cis' if band=='long' else 'Trans')+'   /   '+age,9.2,'Bold')
        assert len(subset)==6
        for k,col,key in [('ctrl',BLUE,'control'),('mut',PINK,'mutant')]:
            p=subset[subset.genotype==k]
            ratios=p.observed/p.conditional
            np.testing.assert_allclose(np.log2(ratios),p.preference)
            np.testing.assert_allclose(np.exp2(p.preference.mean()),match[key])
            keep.append(p.assign(ratio=ratios))
            for off,v in zip([-6,0,6],ratios,strict=True):
                assert 0<=v<=6
                dot(x(v),y+off,col,2.15)
        label(566,y+3,number(match.pct,1)+'%',9.6,'Bold',INK,'right')
    pd.concat(keep,ignore_index=True).to_csv(SRC/'brief_contacts.tsv',index=False,sep='\t',float_format='%.12g')
    end=para(650,'Every mutant is below every control within each comparison. With three libraries per group the smallest two-sided allocation probability is 0.10. The age difference is uncertain. Most strengthened short loops link other sites, and much of the nearby increase tracks the overall contact counts of the two endpoints.',10.,13.9,col=MID)
    assert end<708,end
    foot('Studies    /    investigations/gene_contacts/README.md     ·     reviews/synthesis_contacts/README.md')

def decisions(doc):
    start(doc,4,'Interpretation and decisions','What I think BAP1 does')
    end=para(104,'I favor an early disruption of active chromatin followed by a change in how granule neurons acquire and retain DNA modifications as they mature. The chemical balance changes along genes. Local chromatin helps identify where the total changes. Neither observation specifies an enzyme.',11.,15.3)
    assert end<162,end
    rows=[
        (182,'The early evidence','H2AK119ub shifts toward active elements by P12. In adults, active elements gain 0.49 log₂ units relative to unmarked chromatin. The direction recurs on all four collection dates. Absolute H2AK119ub per nucleus remains unknown. A limiting RING1B pool is still a hypothesis.'),
        (269,'Could the tissue just be younger?','The groups on page 2 differ more at the center than in outer DNA. Varying the proportions of seven normal reference profiles and both lab control ages can shift this contrast by at most 2.35 points on shared sites. It shifts by 13.36 in adults. Missing cell states, regional sampling and differences in nuclear recovery remain possible.'),
        (373,'Does ubiquitin recruit DNMT3A1?','Direct recognition is plausible. Among peaks with little acetylation change, a larger ubiquitin gain accompanies about 1.2 more points of modified CG at 1–2 kb, with little extra at the accessible center. Local activity changes can explain part of the association. Binding, catalysis and retention are separate questions. The adult RNA data give little support to a general fall in Tet transcription.')]
    for j,(y,name,txt) in enumerate(rows):
        rule(y-20)
        heading(y,name)
        end=para(y+19,txt,10.1,14.2)
        assert end<([242,346,454][j]),end
    page.draw_rect((38,468,574,629),color=None,fill=PALE)
    label(50,491,'Next measurement',12.7,'Bold',TEAL)
    end=para(512,'Compare identified granule-lineage nuclei at matched developmental states. Add a cohort around P21 to P12 and adulthood, retain recombination information and link RNA and accessibility to measurements that resolve 5mCG from 5hmCG. Start with the fixed positions on pages 1 and 2.',10.1,14.2,50,559)
    assert end<560,end
    end=para(577,'If the differences disappear within states, test whether altered cell proportions reproduce the bulk result. If they persist, test DNMT3A1 occupancy and whether selective loss of ubiquitin recognition removes the extra DNA gain. A full Dnmt3a knockout could suppress either route.',10.1,14.2,50,559)
    assert end<620,end
    end=para(653,'P21 can show how the differences grow. Establishing their onset would require comparable observations at or before P12. These studies share animals and data across analyses. Both adult DNA assays draw from the same 24 donors. The reference animals do not replicate the Bap1 perturbation.',9.8,14.,col=MID)
    assert end<712,end
    foot('Full evidence    /    SYNTHESIS.md     ·     Manuscript decisions    /    synthesis/papers.md     ·     Synthesis.html')

def build():
    titles=['The DNA comparison','What ubiquitin predicts','Genome organization','Biological implications']
    with pdf.open() as d:
        for p,draw in enumerate([dna,sites,contacts,decisions],1):
            draw(d)
            print('page',p,'placed',flush=True)
        d.set_metadata({'title':'BAP1 and the maturing neuronal genome','author':'Astra · Ferguson Lab review'})
        d.set_toc([[1,t,i+1] for i,t in enumerate(titles)])
        d.subset_fonts()
        raw=d.tobytes(garbage=4,deflate=True,no_new_id=True)
    with pdf.open(stream=raw,filetype='pdf') as d:
        assert len(d)==4 and len(d.get_toc())==4
        for i,p in enumerate(d):
            words=p.get_text('words')
            assert len(words)>140 and all(0<w[0]<w[2]<W and 0<w[1]<w[3]<H for w in words)
            assert all(t in p.get_text() for t in
                       [('447/584','17.15','1.79'),('2,351','7.52','7.29'),('449','0.299','P13'),('2.35','P21','13.36')][i])
            print(i+1,len(words),'words inside sheet')
    (SRC/'brief_sources.sha256').write_text(''.join(f'{v}  {k}\n' for k,v in sorted(HASH.items())))
    (BASE/'Synthesis.pdf').write_bytes(raw)
    print('Synthesis.pdf',len(raw),hashlib.sha256(raw).hexdigest())

if __name__=='__main__':
    build()
