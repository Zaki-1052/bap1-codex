# investigations/evoc_strands/line.py
"""Test a locus-specific position along a straight control age path.

A different change of developmental position at each CpG is allowed.
It still has to work for both components of a two-dimensional state.
"""
from observed import *
from rescale import outside
from scipy.stats import t as student

AXES=[('T_mean','T_gap'),('T_mean','H_mean'),('T_gap','H_gap'),('M_gap','H_gap'),
      ('H_mean','H_gap'),('M_mean','M_gap'),('T_F','H_F'),('T_O','H_O'),('T_F','T_O')]
SPEC=['adult','interaction','from_mutant']
KEYS=['A','B','det','age_x','age_y','effect_x','effect_y','end_x','end_y']


def metrics(y,sgn):
    result={}
    for j,name in enumerate(MEASURED[:3]):
        plus,minus=y[...,j].transpose(2,0,1)
        avg=.5*(plus+minus)
        diff=(plus-minus)*sgn[:,None]
        result[name+'_mean']=avg
        result[name+'_gap']=diff
        result[name+'_F']=avg+.5*diff
        result[name+'_O']=avg-.5*diff
    return result


def moments(x,y,other_x,other_y,spec):
    # x and y are the two state components in the first evaluation sex.
    # other_x and other_y are the components in the second evaluation sex.
    # In the same-sex estimate the two appearances of the adult control
    # in its own wedge product cancel identically. No term in the expanded
    # determinant multiplies two measurements from the same library.
    start=1 if spec=='from_mutant' else 0
    a=x[:,2]-x[:,start]
    b=y[:,2]-y[:,start]
    u=other_x[:,3]-other_x[:,2]
    v=other_y[:,3]-other_y[:,2]
    if spec=='interaction':
        u=u-(other_x[:,1]-other_x[:,0])
        v=v-(other_y[:,1]-other_y[:,0])
    d=a*v-b*u
    if other_x is x:
        wedge=lambda k,l:x[:,k]*y[:,l]-y[:,k]*x[:,l]
        if spec=='interaction':
            alt=wedge(2,3)-wedge(2,1)-wedge(0,3)+wedge(0,1)
        else:alt=wedge(2,3)-wedge(start,3)+wedge(start,2)
        np.testing.assert_allclose(d,alt,atol=1.e-8)
    return np.column_stack([a*v,b*u,d,a,b,u,v,other_x[:,3],other_y[:,3]])


def checks():
    rng=np.random.default_rng(542870)
    a=rng.normal(size=(1000,4))
    b=rng.normal(size=(1000,4))
    timing=rng.uniform(-2,1,len(a))
    for spec in SPEC:
        x,y=a.copy(),b.copy()
        start=1 if spec=='from_mutant' else 0
        for k in [x,y]:
            k[:,3]=k[:,2]+timing*(k[:,2]-k[:,start])
            if spec=='interaction':k[:,3]+=k[:,1]-k[:,0]
        det=moments(x,y,x,y,spec)
        np.testing.assert_allclose(det[:,2],0,atol=1.e-9)
        y[:,3]+=.2*(x[:,2]-x[:,start])
        nonzero=moments(x,y,x,y,spec)
        np.testing.assert_allclose(nonzero[:,2],.2*det[:,3]**2,atol=1.e-9)
    print('Tested heterogeneous time distortions, alternative and row-level expansion.',flush=True)


def directions(d):
    for k,(valid,sign) in masks(matrix(d)).items():
        if k=='all':continue
        yield k,valid,sign
    for k,levels in outside(d):
        if k=='older':continue
        diff=levels[:,0]-levels[:,1]
        yield k,np.isfinite(diff)&(np.abs(diff)>=10),np.sign(diff)


def run():
    checks()
    d,lib,v,n,p,c=harmonized()
    ch=d.chrom.str[3:].astype('i4').values
    depth=n.min((1,2))
    signs=list(directions(d))
    samples=defaultdict(dict);totals=[];raw=[]
    for screen in SPLITS:
        _,held=age_indices(*map(int,screen))
        groups=raw_sets(d,screen)
        for group in GROUPS:
            for name,valid,sign in signs:
                if group!='gain' and name not in ['strong','seven_weeks','nanopore']:continue
                for min_n in (1,3):
                    if min_n==3 and name!='strong':continue
                    z=groups[group]&valid&(depth>=min_n)
                    idx=np.where(z)[0]
                    meta=dict(group=group,orientation=name,depth=min_n)
                    least=len(idx)-np.bincount(ch[idx],minlength=20).max()
                    totals.append(dict(**meta,screen=screen,eligible=int((groups[group]&valid).sum()),n=len(idx),minimum=least))
                    if least<100:continue
                    source=[metrics(v[idx][:,j],sign[idx]) for j in held.T]
                    for ordering in ['same','cross']:
                        for spec in SPEC:
                            if (ordering=='cross' or name!='strong' or min_n==3) and spec!='adult':continue
                            for i,j in AXES:
                                if name!='strong' and (i,j) not in AXES[:3]:continue
                                estimates=[]
                                for sex in (0,1):
                                    first=source[sex]
                                    other=source[sex if ordering=='same' else 1-sex]
                                    signals=moments(first[i],first[j],other[i],other[j],spec)
                                    est=weighted(ch[idx],signals)
                                    estimates.append(est)
                                    raw.append(dict(**meta,screen=screen,sex='FM'[sex],ordering=ordering,spec=spec,x=i,y=j,
                                          **dict(zip(KEYS,est[0]))))
                                samples[group,name,min_n,ordering,spec,i,j][screen]=np.mean(estimates,axis=0)
            print(screen,group,len(raw),flush=True)
    emit(samples,totals,raw)


def emit(samples,totals,raw):
    entries=[]
    def fit(a):
        q=np.mean([a[k] for k in SPLITS],axis=0)
        fields=dict(zip(KEYS,q.T))
        if q[:,3].min()>1. or q[:,3].max()<-1.:
            fields['scaled']=q[:,2]/q[:,3]
            fields['constant_shift_prediction']=q[:,5]*q[:,4]/q[:,3]
        return fields
    for key,record in list(samples.items()):
        if len(record)!=4:continue
        group,orientation,depth,ordering,spec,x,y=key
        first=fit(record)
        targets={group:first}
        for a,b in DIFFERENCES:
            other=samples.get((b,*key[1:]))
            if group==a and other and len(other)==4:
                second=fit(other)
                targets[a+'_minus_'+b]={s:v-second[s] for s,v in first.items() if s in second}
        for label,summary in targets.items():
            for k,values in summary.items():
                w=student.ppf(.975,18)*np.sqrt(18)*values[1:].std()
                entries.append(dict(group=label,orientation=orientation,depth=depth,ordering=ordering,
                  spec=spec,x=x,y=y,stat=k,value=values[0],lo=values[0]-w,hi=values[0]+w))
    frame=pd.DataFrame(entries)
    write(frame,OUTPUT/'line.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(raw),OUTPUT/'line_screens.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(totals),OUTPUT/'line_support.tsv.gz')
    chosen=frame.query("group in ['gain','gain_KR','gain_Aclow'] and orientation=='strong' and depth==1 and spec=='adult' and ordering=='same'")
    print(chosen.pivot(index=['group','x','y'],columns='stat',values='value').round(3).to_string())
    print(chosen.query("x in ['T_mean','T_gap'] and stat in ['det','scaled']").round(4).to_string(index=False))


if __name__=='__main__':run()
