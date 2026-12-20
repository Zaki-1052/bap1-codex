# reviews/synthesis_partner_check/code/paired.py
"""Compare opposing contact choices within the same genes, separation or 5 kb start."""
from metrics import *

def neighbor_pairs(d,votes):
    # Closest locations for a given center and other gene. Distances differ
    # by 5 or 10 kb. Smaller lag wins equal-distance ties.
    tab=d[['chrom_id','focal','partner','center','steps']].copy()
    tab['index']=np.arange(len(tab))
    first=tab.loc[votes==1].rename(columns={'index':'i'})
    second=tab.loc[votes==-1].rename(columns={'index':'j'})
    matches=[]
    for offset in [1,-1,2,-2]:
        cand=first.merge(second.assign(steps=second.steps+offset),on=['chrom_id','focal','partner','center','steps'],validate='one_to_one')
        matches.append(cand[['i','j','steps']].assign(gap=abs(offset)))
    pairs=pd.concat(matches).sort_values(['gap','steps','i','j'])
    taken=set()
    matched=[]
    for i,j in pairs[['i','j']].itertuples(index=False):
        if i not in taken and j not in taken:
            taken.update((i,j))
            matched.append((i,j))
    out=np.zeros(len(tab),int)
    if len(matched):
        i,j=np.asarray(matched).T
        assert np.all(abs(d.steps.values[i]-d.steps.values[j])<=2)
        out[i]=1
        out[j]=-1
    return out

def strata(d,rule,votes):
    labels=['focal']
    if rule!='unmatched':
        labels.append('partner')
    if rule=='lag':
        labels.append('steps')
    if rule in ('center','near'):
        labels.append('center')
    if rule=='near':
        votes=neighbor_pairs(d,votes)
    key=d[labels].copy()
    key['arm']=votes
    key=key[key.arm.ne(0)]
    key['stratum']=key.groupby(labels).ngroup()
    if rule!='unmatched':
        key=key[key.groupby('stratum').arm.transform('nunique').eq(2)].copy()
    counts=key.groupby(['stratum','arm']).focal.transform('size')
    n=key.groupby(['focal','arm']).stratum.transform('nunique')
    key['weight']=1/(counts*n)
    out=[]
    for sign in [1,-1]:
        selected=key[key.arm.eq(sign)]
        np.testing.assert_allclose(selected.groupby('focal').weight.sum(),1)
        out.append((selected.index.to_numpy(),selected.weight.to_numpy()))
    if rule!='unmatched':
        for label in labels:
            a,b=[d.loc[i,[label]].assign(weight=w).groupby(label).weight.sum() for i,w in out]
            pd.testing.assert_series_equal(a,b)
    return out

def covariances(x,w,chrid,include):
    # Ranks are fixed over each complete arm, as in the primary analysis.
    # Retain complete and leave-one-chromosome-out arrays for paired differences.
    z=variable(x,w)
    a,b,g=z[3:]
    dist=np.sign(abs(a-g)-abs(a-b))*.5+.5
    arrs=[np.ones(len(w)),dist,abs(a-g)-abs(a-b)]
    for p,q,r in [z[:3],z[3:]]:
        arrs.extend([p,q,r,p*p,q*q,r*r,p*q,p*r])
    xx=np.array([np.bincount(chrid,weights=v*w,minlength=20)[include] for v in arrs])
    allx=xx.sum(axis=1,keepdims=True)
    means=np.column_stack([allx,allx-xx])
    means/=means[:1].copy()
    rows={'closer':means[1],'abs_gap':means[2]}
    for j,prefix in enumerate(('rho','r')):
        p,q,r,pp,qq,rr,pq,pr=means[3+8*j:11+8*j]
        xp,xq,xr=[np.sqrt(t-s*s) for s,t in ((p,pp),(q,qq),(r,rr))]
        rows[prefix+'_same']=(pq-p*q)/(xp*xq)
        rows[prefix+'_other']=(pr-p*r)/(xp*xr)
        rows[prefix+'_gap']=rows[prefix+'_same']-rows[prefix+'_other']
        rows[prefix+'_scaled']=((pq-p*q)-(pr-p*r))/(xp*np.sqrt((xq*xq+xr*xr)/2))
    return rows

def summary(x):
    n=len(x)-1
    h=t.ppf(.975,n-1)*np.std(x[1:])*np.sqrt(n-1)
    return x[0],x[0]-h,x[0]+h

def evaluate(d,v,name,rule,sg,held):
    arms=strata(d,rule,sg)
    chrom=d.chrom_id.values
    n=np.unique(chrom[arms[0][0]])
    have=np.unique(chrom[arms[1][0]])
    if len(n)<10 or len(have)<10 or not np.array_equal(n,have):
        return [],[],[]
    if min(round(w.sum()) for i,w in arms)<40:
        return [],[],[]
    support=[]
    results=[]
    matrices=[]
    for k,(ix,w) in zip(['same','other'],arms):
        single=d.loc[ix]
        hs,ho=[x[ix] for x in held]
        hs0,ho0=side(single)
        payload=dict(selection=name,matching=rule,favored=k,n=len(ix),nchr=len(n),
                     genes=round(w.sum()),partners=single.partner.nunique(),
                     central_bins=single.groupby(['chrom','center']).ngroups,
                     genomic_kb=np.average(single.steps*5,weights=w),
                     P13_ratio=np.average(hs0,weights=w)/np.average(ho0,weights=w),
                     adult_ratio=np.average(hs,weights=w)/np.average(ho,weights=w),
                     adult_same=np.average(np.sign(hs-ho)*.5+.5,weights=w))
        support.append(payload)
        u=v[ix]
        x={}
        for key in TERMS:
            scores=[]
            for j in (0,1):
                arr=triple(u,j,key)
                measure=covariances(arr,w,chrom[ix],n)
                if j==0 and key in ['T','F']:
                    reference=direct(arr,w)
                    for metric in ('rho_same','rho_other','rho_gap','closer','r_gap'):
                        np.testing.assert_allclose(measure[metric][0],reference[metric],atol=1e-9)
                scores.append(measure)
            x[key]={m:(scores[0][m]+scores[1][m])/2 for m in scores[0]}
        for synth,a,b in [('FminusT','F','T'),('HminusT','H','T')]:
            x[synth]={m:x[a][m]-x[b][m] for m in x[a]}
        matrices.append(x)
    (a,b)=matrices
    contrasts={k:{j:a[k][j]-b[k][j] for j in a[k]} for k in a}
    for arm,x in zip(['same','other','difference'],[a,b,contrasts]):
        for key,metrics in x.items():
            for m,y in metrics.items():
                est,lo,hi=summary(y)
                results.append(dict(selection=name,matching=rule,favored=arm,target=key,metric=m,
                                    estimate=est,genomic_lo=lo,genomic_hi=hi))
    records=[]
    if name=='any' and rule in ('near','lag','genes'):
        for k,(idx,w) in zip(['same','other'],arms):
            records.append(pd.DataFrame(dict(assignment=rule,arm=k,triple=idx,weight=w)))
    return support,results,records

def main():
    d,v=setup('grid')
    s,a=side(d)
    ss,aa=side(d,age='adult')
    run=[];results=[];allrecords=[]
    for name,sg in [('any',np.sign(s-a)),('repeat',np.where(np.sign(s-a)==np.sign(ss-aa),np.sign(s-a),0)),
             ('strong',np.select([s>1.5*a,a>1.5*s],[1,-1],default=0)),
             ('both_strong',np.select([(s>1.5*a)&(ss>1.5*aa),(a>1.5*s)&(aa>1.5*ss)],[1,-1],default=0)),
             ('whole15',np.where(d.inside15,np.sign(s-a),0)),
             ('both_strong15',np.select([(s>1.5*a)&(ss>1.5*aa)&d.inside15,(a>1.5*s)&(aa>1.5*ss)&d.inside15],[1,-1],default=0))]:
        for rule in ['unmatched','genes','lag','center','near']:
            p,rows,idx=evaluate(d,v,name,rule,sg,(ss,aa))
            if len(p)==0:
                print('unsupported',name,rule,flush=True)
                continue
            run+=p
            results+=rows
            allrecords+=idx
            print(name,rule,p[0]['genes'],p[1]['genes'],*[round(k['adult_same'],2) for k in p],
             [(r['target'],r['favored'],round(r['estimate'],3)) for r in rows if r['metric']=='rho_gap' and r['target'] in ['F','T']],flush=True)
    write(run,'paired_support.tsv')
    write(results,'paired.tsv.gz')
    write(pd.concat(allrecords),'assignments.tsv.gz')
    report('paired')

if __name__=='__main__':main()
