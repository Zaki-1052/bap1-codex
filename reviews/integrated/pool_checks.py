# reviews/integrated/pool_checks.py
"""Delete adult pairs or a batch from selection as well as response.

The full 500 bp study grid supplies windows independently of the sign
of the original screen. For strand effects use only its uniform 0.5%
probability sample, with no enrichment for normal age changes.
"""
from common import *
import sys
from scipy.stats import t

HERE=Path(__file__).resolve().parent
INV=R/'investigations'
sys.path.insert(0,str(INV/'evoc_strands'))
import verify as evo
import primary as em
sys.path.insert(0,str(INV/'regulatory_dna'))
import replication as reg

PAIRS=['F1','F2','M1','M2']
MAIN=['calibrated_KR','calibrated_Ac','calibrated_KR_minus_Ac','local_ub_KR_minus_Ac',
      'chromatin_KR_minus_Ac','evoc_slope_T','evoc_slope_M','evoc_slope_H','em_slope_T']


def primary():
    regdir=INV/'regulatory_dna/results'
    logs={}
    for method,f,mode,model in [
        ('calibrated','gain_quadratic_main_assignments.tsv.gz','core','calibrated'),
        ('chromatin','gain_quadratic_main_assignments.tsv.gz','common','full'),
        ('local_ub','geography_screens.tsv.gz','rise','Ub')]:
        u=read(regdir/f)
        if method=='local_ub':u=u.rename(columns={'scope':'mode'})
        z=u[(u['mode']==mode)&(u.model==model)].copy()
        z['pair']=z.test_sex+(3-z.adult).astype(str)
        assert z.groupby(['pair','arm']).size().eq(2).all()
        p=z.groupby(['pair','arm']).total_adult.mean().unstack().loc[PAIRS]
        np.testing.assert_allclose(p['case']-p['other'],p['difference'])
        for k,label in [('case','KR'),('other','Ac'),('difference','KR_minus_Ac')]:
            logs[method+'_'+label]=p[k].to_numpy()
    for study in ['evoc','em']:
        if study=='evoc':
            x=read(INV/'evoc_strands/results/estimates.tsv.gz')
            p=x.query("group=='gain' and rule=='each1' and term=='A' and contrast=='adult'")
            for key in ['T','M','H']:
                logs['evoc_slope_'+key]=p[p.field==key][PAIRS].to_numpy().ravel()
        else:
            q=read(INV/'em_strands/results/effects.tsv.gz')
            p=q.query("group=='gain' and coverage=='each1' and effect=='mut_minus_ctrl' and response=='strand_T' and term=='A'")
            logs['em_slope_T']=p[PAIRS].to_numpy().ravel()
    results=[]
    for term,vals in logs.items():
        assert np.isfinite(vals).all() and len(vals)==4
        row=dict(term=term,**dict(zip(PAIRS,vals)),value=vals.mean())
        margin=t.ppf(.975,3)*vals.std(ddof=1)/2
        row.update(lo=vals.mean()-margin,hi=vals.mean()+margin,min_drop=(vals.sum()-vals.max())/3,
          max_drop=(vals.sum()-vals.min())/3,B1=np.mean(vals[0::2]),B2=np.mean(vals[1::2]))
        results.append(row)
    data=pd.DataFrame(results)
    print(data[data.term.isin(MAIN)].round(4).to_string(index=False),flush=True)
    write(data,HERE/'observed_pairs.tsv',float_format='%.11g')


def deletion():
    for excluded in ['none',*PAIRS,'B1','B2']:
        lost=[p for p in PAIRS if p==excluded or excluded=='B'+p[1]]
        for key in PAIRS:
            if key in lost:continue
            if excluded=='none':
                train=[k for k in PAIRS if k[1]!=key[1]]
            else:train=[k for k in PAIRS if k not in lost and k!=key]
            assert key not in train and not set(train)&set(lost)
            yield excluded,key,train


def raw(y,markers,lab,early,adult,test):
    y0=y[0][:,early].mean(1)
    y1=y[0][:,adult].mean(1)
    a=y1-y0>=20
    kr,ac=markers
    ix=np.flatnonzero(a&(kr|ac))
    case=kr[ix]
    h0=y[1][:,early].mean(1)
    h1=y[1][:,adult].mean(1)
    # Exact balance of four screening bins. No data-dependent calibration.
    k=np.floor(np.column_stack([y0[ix],y1[ix],h0[ix],h1[ix]])/[10.,10.,5.,5.]).astype('i4')
    _,b=np.unique(k,axis=0,return_inverse=True)
    freq=np.bincount(2*b+case.astype(int),minlength=2*(b.max()+1)).reshape(-1,2)
    mass=freq.min(1)
    assert mass.sum()>100
    w=mass[b]/freq[b,case.astype(int)]
    fields=['T','H','M']
    result={'normal_gain':a.sum()}
    for state,where in [('KR',case),('Ac',~case)]:
        keep=where&(w>0)
        j=ix[keep]
        q=w[keep]/w[keep].sum()
        result[state+'_eligible']=where.sum()
        result[state+'_kept']=len(j)
        result[state+'_effective']=1./(q@q)
        for mark,mat in zip(fields,y):
            result[state+'_'+mark]=q@(mat[j,test+4]-mat[j,test])
            result[state+'_C_'+mark]=q@mat[j,test]
    for key in [*fields,*['C_'+s for s in fields]]:
        result['diff_'+key]=result['KR_'+key]-result['Ac_'+key]
    return result


def assay_grid(x):
    f,samples,count=evo.extract()
    F,U,D,_=em.decode()
    pd.testing.assert_frame_equal(f,F)
    ids=np.flatnonzero(f.background)
    y,n=evo.percentages(count[ids])
    m=f.iloc[ids]
    key=pd.MultiIndex.from_frame(x[['chrom','start']])
    index=key.get_indexer(pd.MultiIndex.from_frame(m[['chrom','start']]))
    use=index>=0
    j=index[use]
    assert len(j)>40000 and (x.start.values[j]==m.start.values[use]).all()
    A=em.matrix(m[use])
    assert em.TERMS[1]=='A'
    Y=(y[use,:,0,:3]-y[use,:,1,:3])
    V=(U[ids[use],:,0]-U[ids[use],:,1])
    N=n[use].min(axis=2)
    B=D[ids[use]].min(axis=2)
    print('independent random sample',len(j),'CpGs',len(np.unique(j)),'windows',flush=True)
    return j,A,Y,V,N,B,m[use].reset_index(drop=True),samples


def slopes(data,totals,early,adult,test,key):
    j,A,Y,V,N,B,f,samples=data
    t=totals[j]
    normal=(t[:,adult].mean(1)-t[:,early].mean(1))>=20.
    sample=samples.iloc[test]
    assert sample.sex[0].upper()==key[0] and sample.batch==int(key[1]) and sample.condition=='control'
    assert samples.iloc[test+4].condition=='mutant'
    r=em.PAIRS.index(key)
    assert em.SAMPLES[r]=='ctrl_'+key and em.SAMPLES[r+4]=='mut_'+key
    if len(adult)==2 and len({PAIRS[k-8][1] for k in adult})==1:
        expected='gain'+str(early[0]+1)+PAIRS[adult[0]-8][1]
        np.testing.assert_array_equal(normal,f[expected])
    out={}
    for depth in [1,3]:
        mask=normal&(N[:,[test,test+4]].min(1)>=depth)&(B[:,[r,r+4]].min(1)>=depth)
        Z=np.column_stack([Y[mask,test+4]-Y[mask,test],V[mask,r+4]-V[mask,r]])
        assert np.isfinite(Z).all() and mask.sum()>=500
        fit,_,rank,sv=np.linalg.lstsq(A[mask],Z,rcond=None)
        assert rank==7 and sv.max()/sv.min()<100
        out['n'+str(depth)]=mask.sum()
        for h,k in enumerate(['T','M','H','EM']):
            out['coef_'+str(depth)+'_'+k]=fit[1,h]
    return out


def run():
    primary()
    frame=reg.frame()
    data=assay_grid(frame)
    totals=[frame[[f'{mark}{i}' for i in range(16)]].to_numpy(float) for mark in ['total','hmc','mc']]
    _,marks=reg.raw_markers(frame,'pooled','main')
    K=marks[:,0]&marks[:,1];L=marks[:,2]
    groups=K&~L,L&~K
    records=[]
    for excluded,key,train in deletion():
        test=PAIRS.index(key)+8
        adult=[PAIRS.index(p)+8 for p in train]
        for e in [0,1]:
            early=[e,e+2]
            results=raw(totals,groups,frame,early,adult,test)
            results.update(slopes(data,totals[0],early,adult,test,key))
            records.append(dict(exclude=excluded,source=key,discovery=','.join(train),P12=e+1,**results))
        print(excluded,key,train,'assignments',len(records),flush=True)
    u=pd.DataFrame(records)
    assert len(u)==40
    write(u,HERE/'rescreen_assignments.tsv',float_format='%.11g')
    v=u.groupby('exclude').mean(numeric_only=True).drop(columns='P12').reset_index()
    assert np.isclose(v.loc[v.exclude=='none','diff_T'].item(),-15.0180388512,atol=1.e-6)
    write(v,HERE/'rescreen.tsv',float_format='%.11g')
    print(v[['exclude','normal_gain','KR_T','Ac_T','diff_T','diff_C_T','diff_C_H','n1','coef_1_T','coef_1_M','coef_1_H','coef_1_EM','coef_3_T','coef_3_EM']].round(4).to_string(index=False))


if __name__=='__main__':run()
