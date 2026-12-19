# investigations/sequence/preferences.py
"""Construct orientation-aware biochemical preference predictors before loading any neural data."""
from itertools import product
import numpy as np
import pandas as pd
import openpyxl
from sources import SRC,TAB,KEEP,read,write,hash_file,io,zipfile

LABELS=['A','B','TM','TH','E1','E2','D1','gc','extra_cg']
NAMES={'A':'DNMT3A','B':'DNMT3B','TM':'TET, 5mC substrate','TH':'TET, 5hmC substrate',
       'E1':'EC50 first','E2':'EC50 further','D1':'DNMT1 ordinal'}
STYLES=['primary','max_strand','geometric','rescue','tet1','tet2','titration1','titration2','forward','reverse']
LETTERS='ACGT'
TRANS=str.maketrans('ACGT','TGCA')


def rc(seq):
    return seq[::-1].translate(TRANS)


def patterns(n):
    return [''.join(s[:n])+'CG'+''.join(s[n:]) for s in product(LETTERS,repeat=2*n)]


def source(table,prefix,contains):
    files=read(TAB/(table+'.tsv'))
    sel=files[(files.article==prefix)&files.name.str.contains(contains,regex=False)]
    f=SRC/sel.name.item()
    assert hash_file(f)==sel.sha256.item()
    return f


def enzymology():
    f=source('dnmt_tables','PMC7335073','MOESM4')
    b=openpyxl.load_workbook(f,read_only=True,data_only=True)
    assert b.sheetnames==['Activity data','eRRBS data']
    rows=[]
    for sheet,prefix in zip(b,['activity','rescue']):
        assert sheet.max_row==4100
        for seq,r in zip(patterns(3),sheet.iter_rows(min_row=5),strict=True):
            assert all(r[k].value.replace(' ','')==seq for k in [0,3,6])
            a,bval,ratio=[r[k].value for k in [1,4,7]]
            assert a>0 and bval>0 and abs(bval/a-ratio)<1e-8
            flags=[]
            for k in [1,4]:
                color=r[k].fill.fgColor.value
                assert color in ['00000000','FFFFFF00']
                flags.append(color=='FFFFFF00')
            rows.append(dict(context=seq,kind=prefix,A=a,B=bval,limit_A=flags[0],limit_B=flags[1],ratio=ratio))
    b.close()
    d=pd.DataFrame(rows)
    a=d[d.kind=='activity'].set_index('context').copy()
    e=d[d.kind=='rescue'].set_index('context')
    assert (a.limit_A.sum(),a.limit_B.sum())==(13,2) and not (e.limit_A|e.limit_B).any()
    a['rescue_A']=e.A
    a['rescue_B']=e.B
    fig=source('dnmt_tables','PMC7335073','MOESM5')
    ratios=pd.read_excel(fig,sheet_name='1e',skiprows=2,usecols=[0,1],header=None)
    ratios.index=ratios[0].str.replace(' ','')
    assert ratios.index.is_unique and set(ratios.index)==set(a.index)
    a['figure']=ratios[1]
    for col in ['figure','ratio']:
        a[col+'_rank']=a[col].rank(ascending=False)
    checks=[]
    for ctx,cited in [('ATTCGATG',131),('AGGCGCCC',4092)]:
        row=a.loc[ctx]
        checks.append(dict(context=ctx,cited_rank=cited,supplement_rank=row.ratio_rank,figure1e_rank=row.figure_rank,
                           ratio_rank_rc=a.loc[rc(ctx),'ratio_rank'],figure1e_rank_rc=a.loc[rc(ctx),'figure_rank']))
    write(pd.DataFrame(checks),TAB/'ratio_discrepancy.tsv')
    write(a[['A','B','rescue_A','rescue_B','ratio','figure']].corr().rename_axis('variable').reset_index(),
          TAB/'gao_correlations.tsv')
    print('Gao rank audit',checks)
    print('Ratios agree at tolerance 1e-8',np.isclose(a.ratio,a.figure,atol=1e-8,rtol=0).sum())
    print('ratio Pearson r',a.ratio.corr(a.figure))
    # Fig. 1c describes the *most preferred* sequences. Top-context enrichments
    # need not preserve the marginal rank of four group means over the full table.
    rows=[]
    for col in ['A','B','rescue_A','rescue_B']:
        for rank in [50,100,200,4096]:
            best=a.nlargest(rank,col)
            for base in 'ACGT':
                part=best[best.index.str[5]==base]
                rows.append(dict(source=col,top=rank,right=base,n=len(part),avg=part[col].mean()))
    write(pd.DataFrame(rows),TAB/'gao_preference_check.tsv')
    assert set(a.nlargest(50,'A').index.str[5])=={'C','T'}
    assert set(a.nlargest(50,'B').index.str[5])=={'A','G'}
    return a.drop(columns=['kind','ratio','figure','figure_rank','ratio_rank'])


def oxidation():
    f=source('public_tables','PMC8786823','MOESM4')
    raw=pd.read_excel(f,sheet_name='Tabelle1',skiprows=4,header=None,usecols=range(5))
    raw.columns=['context','TM1','TH1','TM2','TH2']
    raw.index=raw.pop('context').str.replace(' ','')
    assert list(raw.index)==patterns(2) and raw.min().min()>0
    fold=raw.max()/raw.min()
    print('TET fold ranges',fold.to_dict())
    np.testing.assert_allclose(fold,[22,8.5,69,25],rtol=.06)
    q=raw/raw.mean()
    for code in ['TM','TH']:
        q[code]=(q[code+'1']+q[code+'2'])/2
    return q


def ec50():
    f=source('public_tables','PMC13659243','supplemental_files.zip')
    with zipfile.ZipFile(f) as z:
        b=io.BytesIO(z.read('TET_NAR_Supplementary_file_2.xlsx'))
    frames=[];report=[]
    for i,(key,n) in enumerate([('B2',469),('B4',730)],1):
        t=pd.read_excel(b,sheet_name=key)
        assert len(t)==n and t['4-mer'].nunique()==16 and t['10-mer'].str[3:7].equals(t['4-mer'])
        assert t['10-mer'].str[4:6].eq('CG').all()
        names=['EC50_1','EC50_2']
        assert (t[names]>0).all().all()
        h=np.log(t[names]).groupby(t['4-mer']).mean()
        # Lower EC50 corresponds to more favorable substrate. The two titrations use
        # separate relative scales and their profiles have equal weight.
        scores=np.exp(-h)
        scores/=scores.mean()
        assert list(scores.index)==patterns(1)
        scores.columns=[f'E{j}_{i}' for j in [1,2]]
        frames.append(scores)
        for context,r in scores.iterrows():
            report.append(dict(sheet=key,context=context,n=(t['4-mer']==context).sum(),
                               rel_first=r.iloc[0],rel_further=r.iloc[1]))
    write(pd.DataFrame(report),TAB/'titration_profiles.tsv')
    q=pd.concat(frames,axis=1)
    for j in [1,2]:
        q[f'E{j}']=(q[f'E{j}_1']+q[f'E{j}_2'])/2
    return q


def maintenance():
    f=source('dnmt1_tables','PMC7381644','MOESM4')
    tabs=pd.read_excel(f,sheet_name=['6a','6b','6c'],skiprows=3,header=None)
    a,b,c=[df.set_index(0)[1] for df in tabs.values()]
    assert list(a.index)==list(b.index)==list(c.index) and a.equals(b)
    assert ((a!=c)&(a=='0.8-1')&(c=='0.6-0.8')).sum()==(a!=c).sum()==35
    c.index=c.index.str.replace(' ','')
    # Source 6c includes a bin mistakenly merged into 0.8-1 in 6a and 6b.
    # Scores are ordinal, without interpreting gaps between groups as biochemical rates.
    category=c.map({'<0.4':1,'0.4-0.6':2,'0.6-0.8':3,'0.8-1':4,'>1':5})
    assert category.is_monotonic_increasing and sorted(c.index)==patterns(2)
    print('DNMT1 shape',category.value_counts().sort_index().to_dict())
    checks=[]
    for seq,ref in [('TACGTA',1),('TCCGTA',2),('CCCGGA',170),('CGCGAG',254),('TACGGA',32),('GGCGGC',177)]:
        checks.append(dict(context=seq,bucket=c.at[seq],cited_rank=ref,reversed_sheet_order=c.index[::-1].get_loc(seq)+1))
    write(pd.DataFrame(checks),TAB/'maintenance_audit.tsv')
    return category.rename('D1').to_frame()


def combined():
    a=enzymology()
    for b,depth in [(oxidation(),1),(ec50(),2),(maintenance(),1)]:
        z=b.reindex(a.index.str[depth:-depth])
        z.index=a.index
        a=a.join(z,validate='1:1')
    assert not a.isna().any().any() and list(a.index)==patterns(3)
    return a


def scores(d,style):
    cases=d.index.tolist()
    reverse=d.loc[[rc(seq) for seq in cases]].copy()
    reverse.index=d.index
    a=d[LABELS[:-2]].to_numpy(float)
    b=reverse[LABELS[:-2]].to_numpy(float)
    if style=='rescue':
        a[:,:2]=d[['rescue_A','rescue_B']]
        b[:,:2]=reverse[['rescue_A','rescue_B']]
    if style in ['tet1','tet2']:
        cols=['TM'+style[-1],'TH'+style[-1]]
        a[:,2:4]=d[cols]
        b[:,2:4]=reverse[cols]
    if style in ['titration1','titration2']:
        cols=['E1_'+style[-1],'E2_'+style[-1]]
        a[:,4:6]=d[cols]
        b[:,4:6]=reverse[cols]
    if style=='max_strand':u=np.maximum(a,b)
    elif style=='geometric':u=np.sqrt(a*b)
    elif style=='forward':u=a
    elif style=='reverse':u=b
    else:u=(a+b)/2
    arr=np.log(u)
    arr[:,6]=u[:,6]  # 5 ordinal groups only
    gc=[s.count('C')+s.count('G')-2 for s in cases]
    extra=[s.count('CG')-1 for s in cases]
    arr=np.column_stack([arr,gc,extra])
    avg=arr.mean(0);sd=arr.std(0)
    return (arr-avg)/sd,avg,sd


def main():
    KEEP.mkdir(exist_ok=True)
    d=combined()
    arrays=[];scale=[]
    for style in STYLES:
        a,m,s=scores(d,style)
        arrays.append(a)
        scale.extend(dict(method=style,feature=var,center=mu,sd=sig) for var,mu,sig in zip(LABELS,m,s))
    scores_all=np.stack(arrays)
    words=np.array(d.index.tolist())
    comp=np.array([d.index.get_loc(rc(t)) for t in words])
    np.testing.assert_array_equal(comp[comp],np.arange(len(words)))
    assert np.sum(comp==np.arange(len(words)))==64
    for j in range(len(STYLES)-2):
        np.testing.assert_allclose(scores_all[j],scores_all[j,comp],rtol=0,atol=1e-12)
    np.testing.assert_allclose(scores_all[-2],scores_all[-1,comp],rtol=0,atol=1e-12)
    q=(d.limit_A|d.limit_B).to_numpy()
    risk=q|q[comp]
    write(pd.DataFrame(scale),TAB/'scales.tsv')
    p=pd.DataFrame(scores_all[0],columns=LABELS)
    write(p.corr().rename_axis('feature').reset_index(),TAB/'reference_correlations.tsv')
    print(p.corr().round(3))
    print('Risk one or both strands',risk.sum())
    f=KEEP/'profiles.npz'
    np.savez_compressed(f,words=words,complement=comp,profiles=scores_all,risk=risk,
                        labels=np.array(LABELS),styles=np.array(STYLES))
    with np.load(f) as z:
        np.testing.assert_array_equal(z['profiles'],scores_all)
    write(pd.DataFrame([dict(path=f.name,bytes=f.stat().st_size,sha256=hash_file(f))]),TAB/'profile_hash.tsv')


def load():
    f=KEEP/'profiles.npz'
    assert read(TAB/'profile_hash.tsv').sha256.item()==hash_file(f)
    with np.load(f) as z:
        assert z['labels'].tolist()==LABELS and z['styles'].tolist()==STYLES
        return z['words'],z['complement'],z['profiles'],z['risk']


if __name__=='__main__':main()
