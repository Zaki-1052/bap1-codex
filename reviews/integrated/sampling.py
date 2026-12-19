# reviews/integrated/sampling.py
"""Does the 5mCG and 5hmCG split differ between probability samples?

This post hoc check was motivated by the near-equal contributions in
the 0.5 percent rescreen. Compare both samples on exactly the same
selection and coverage criteria, excluding shared sites in one test.
"""
from pool_checks import evo,em,PAIRS,HERE,read,write,pd,np,t
from itertools import product

FIELDS=['T','M','H','EM','M_minus_H','M_minus_halfT']
SEED=3147592


def fit(x,y,c):
    assert np.all(np.diff(c.astype(int))>=0)
    bounds=c.searchsorted(np.arange(1,21))
    moments=np.stack([x[u:v].T@np.column_stack([x[u:v],y[u:v]]) for u,v in zip(bounds,bounds[1:])])
    total=moments.sum(axis=0)
    block=np.concatenate([total[None],total[None]-moments])
    k=x.shape[1]
    co=np.linalg.solve(block[:,:,:k],block[:,:,k:])[:,1,:]
    np.testing.assert_allclose(co[0],np.linalg.lstsq(x,y,rcond=None)[0][1],atol=1e-9)
    return co


def results():
    f,s,z=evo.extract()
    d,em_value,deep,_=em.decode()
    pd.testing.assert_frame_equal(f,d)
    v,n=evo.percentages(z)
    a=em.matrix(f)
    c=f.chrom.str[3:].astype(int).to_numpy()
    t=f['tail'].values
    b=f.background.values
    rng=np.random.default_rng(SEED)
    # One split per site is retained across donors and all four selections.
    # About 0.5% of cases per partition before the coverage restriction.
    split=rng.integers(30,size=len(f))
    masks={'target':t,'uniform':b,'target_only':t&~b,'uniform_only':b&~t}
    for j in range(30):masks['partition'+str(j)]=t&(split==j)
    output=[];support=[]
    for label,take in masks.items():
        estimates=[]
        for key,e in product(PAIRS,[1,2]):
            loc=PAIRS.index(key)+8
            r=em.PAIRS.index(key)
            code=str(e)+str(3-int(key[1]))
            gain=f['gain'+code].values
            ok=take&gain&(n[:,[loc,loc+4]].min((1,2))>=1)&(deep[:,[r,r+4]].min((1,2))>=1)
            x=v[ok,loc+4]-v[ok,loc]
            y=em_value[ok,r+4]-em_value[ok,r]
            resp=np.column_stack([x[:,0,:3]-x[:,1,:3],y[:,0]-y[:,1]])
            resp=np.column_stack([resp,resp[:,1]-resp[:,2],resp[:,1]-.5*resp[:,0]])
            coef=fit(a[ok],resp,c[ok])
            estimates.append(coef)
            support.append(dict(sample=label,pair=key,screen=code,n=ok.sum(),**dict(zip(FIELDS,coef[0]))))
        output.append((label,np.mean(estimates,axis=0)))
    prior=read(HERE/'rescreen.tsv').set_index('exclude').loc['none']
    np.testing.assert_allclose(output[1][1][0,:4],prior[['coef_1_'+k for k in FIELDS[:4]]].to_numpy(float),atol=1.e-9)
    output.extend([('uniform_minus_target',output[1][1]-output[0][1]),
            ('disjoint_difference',output[3][1]-output[2][1])])
    records=[]
    for label,m in output:
        delta=t_dist()*np.std(m[1:],axis=0)*np.sqrt(18.)
        for k,field in enumerate(FIELDS):records.append(dict(sample=label,term=field,value=m[0,k],lo=m[0,k]-delta[k],hi=m[0,k]+delta[k]))
    table=pd.DataFrame(records)
    write(table,HERE/'sampling.tsv',float_format='%.11g')
    write(pd.DataFrame(support),HERE/'sampling_support.tsv',float_format='%.11g')
    h=table[~table['sample'].str.startswith('partition')]
    print(h[h.term.isin(['T','M','H','M_minus_H'])].round(4).to_string(index=False))
    p=table[table['sample'].str.startswith('partition')&table.term.eq('M_minus_H')]
    print('partitions of the main sampled sites',p.value.describe().to_dict(),int((p.value>=0).sum()),'H at least as large as M',flush=True)


def t_dist():return t.ppf(.975,18)


def fixed_support():
    q=read(HERE/'matched_reference_levels.tsv')
    rows=[]
    labels=['Granule','Purkinje','Golgi','MLI','MLI_Cdh22','Bergmann','Oligo','P7','P21','P12_C']
    larger=labels+['Astro','Endo','OPC','PLI','VLMC']
    q=q[q.early_refs]
    keys=['mature','mode','model','suffix','screen_batch','held_sex','held_batch']
    for k,x in q.groupby(keys):
        z=x.set_index('arm')
        diff=z.loc['KR',larger+['adult_C','adult_M']].astype(float)-z.loc['Ac',larger+['adult_C','adult_M']].astype(float)
        observed=diff.adult_C-diff.adult_M
        for panel in [labels,larger]:
            if k[0]==7 and len(panel)>10:continue
            u=diff[panel]
            assert np.isfinite(u).all()
            span=u.max()-u.min()
            rows.append(dict(**dict(zip(keys,k)),profiles=len(panel),observed=observed,span=span,
                             excess=observed-span,lower=u.idxmin(),upper=u.idxmax(),
                             minimum_variation=observed/span))
    f=pd.DataFrame(rows)
    write(f,HERE/'coverage_sensitivity.tsv')
    print(f.groupby(['mature','mode','model','profiles'])[['observed','span','excess','minimum_variation']].mean().round(3))


if __name__=='__main__':
    fixed_support()
    results()
