# investigations/em_strands/sides.py
"""Oriented amounts and the same-dyad odds diagnostic on common EM support."""
from primary import *
import flank_basis as basis
from collections import defaultdict

PREF=['all','strong','aligned','opposed','strong_TET','shift']
MIN_N=100
MARKS=['gain_KR','gain_Aclow','gain_remainder','gain_both_ac','gain_neither_noac']
GROUPS=[*POP,*MARKS]
COMPARE=[('gain','stable'),('gain','loss'),('gain_KR','gain_Aclow'),
         ('gain_KR','gain_neither_noac'),('gain_Aclow','gain_neither_noac'),('gain_Aclow','loss_ac_loss')]
COLUMNS=['n','ctrl_high','ctrl_low','mut_high','mut_low','ctrl_higher','ctrl_lower','ctrl_tied',
         'mut_higher','mut_lower','mut_tied','delta_high_down5','delta_high_up5','delta_low_down5','delta_low_up5',
         'gap_up5','gap_down5','mean_up5','mean_down5','same_sign','direction_exchange',
         'c_forward','c_reverse','m_forward','m_reverse','cross_F','cross_R','ctrl_ratio','mut_ratio',
         'high_is_plus','abs_A','oriented_tm']
LEVELS=['ctrl_mean','mut_mean','mean_change','high_change','low_change','ctrl_gap','mut_gap','gap_change',
        'ctrl_alloc','mut_alloc','alloc_change','log2_cross','delta_frequency','delta_orientation',
        'ctrl_discordance','mut_discordance','depth_effect']


def raw_sets(d,label):
    group={}
    for k in POP:
        if k=='background':q=d.background
        elif k=='stable':q=d.background & d[k+label]
        else:q=d['tail'] & d[k+label]
        group[k]=q.to_numpy()
    a,b=group['gain_both'],group['gain_ac_loss']
    group['gain_KR']=a&~b
    group['gain_Aclow']=b&~a
    group['gain_remainder']=group['gain']&~a&~b
    group['gain_both_ac']=a&b
    group['gain_neither_noac']=group['gain_neither']&~b
    assert np.array_equal(group['gain'],np.stack([group[k] for k in MARKS[:4]]).sum(0))
    return group


def masks(X):
    _,a,_,tm,_,shift,s_tm=X.T
    one=np.ones(len(X))
    sign=np.sign(a)
    choose=np.abs(a)>=1.
    # Palindromes have no preferred side. The first row is for all-site
    # regression, dyad means, and checking the raw plus-minus direction.
    return {'all':(one.astype(bool),one),'strong':(abs(a)>=2,sign),
         'aligned':(choose&(sign*tm>=.5),sign),'opposed':(choose&(sign*tm<=-.5),sign),
         'strong_TET':(abs(tm)>=1,np.sign(tm)),
         'shift':((abs(shift)>=1)&(np.sign(shift)*s_tm>=.5),np.sign(shift))}


def summarize_pair(s,sign,X,y,n):
    # y is site x [control, mutant] x strand. The two estimates per
    # dyad have equal weight, irrespective of read depth.
    assert np.isfinite(y).all() and (n>0).all() and set(sign)<={-1.,1.}
    side=(sign<0).astype(int)
    i=np.arange(len(y))
    h=y[i,:,side]
    l=y[i,:,1-side]
    ratio=np.log2(n[i,:,side]/n[i,:,1-side])
    p=h/100.*(1-l/100.)
    q=l/100.*(1-h/100.)
    np.testing.assert_allclose(h-l,100*(p-q),atol=1.e-8)
    diff=h-l
    d=diff[:,1]-diff[:,0]
    dhi=h[:,1]-h[:,0]
    dlo=l[:,1]-l[:,0]
    du=(dhi+dlo)/2
    greater=lambda a:a>5+1.e-8
    lower=lambda a:a< -5-1.e-8
    def order(v):
        return [v>1.e-8,v< -1.e-8,abs(v)<=1.e-8]
    u=np.column_stack([np.ones(len(s)),h[:,0],l[:,0],h[:,1],l[:,1],
         *order(diff[:,0]),*order(diff[:,1]),lower(dhi),greater(dhi),lower(dlo),greater(dlo),
         greater(d),lower(d),greater(du),lower(du),greater(dhi)&greater(dlo)|lower(dhi)&lower(dlo),
         lower(dhi)&greater(dlo),p[:,0],q[:,0],p[:,1],q[:,1],p[:,1]*q[:,0],q[:,1]*p[:,0],
         ratio,side==0,abs(X[:,1]),sign*X[:,3]])
    assert u.shape[1]==len(COLUMNS)
    raw=np.column_stack([np.bincount(s-1,weights=x,minlength=19) for x in u.T])
    m=raw.sum(0,keepdims=True)
    z=np.concatenate([m,m-raw])
    assert z[:,0].min()>=MIN_N
    avg=z/z[:,:1]
    a=dict(zip(COLUMNS,avg.T))
    mx=(a['ctrl_high']+a['ctrl_low'])/2
    my=(a['mut_high']+a['mut_low'])/2
    gap=a['ctrl_high']-a['ctrl_low']
    gapm=a['mut_high']-a['mut_low']
    g0=a['c_forward']+a['c_reverse']
    g1=a['m_forward']+a['m_reverse']
    b0=a['c_forward']/g0
    b1=a['m_forward']/g1
    # The point gap is 100 * discordance * (2 * allocation - 1).
    # Use the exact two-term difference with symmetric averages.
    frequency=(g1-g0)*(b1+b0-1)*100
    allocation=(b1-b0)*(g1+g0)*100
    np.testing.assert_allclose(gapm-gap,frequency+allocation,atol=1.e-7)
    np.testing.assert_allclose(a['ctrl_higher']+a['ctrl_lower']+a['ctrl_tied'],1.)
    np.testing.assert_allclose(a['mut_higher']+a['mut_lower']+a['mut_tied'],1.)
    assert min(a['cross_F'].min(),a['cross_R'].min(),g0.min(),g1.min())>0
    aux=np.column_stack([mx,my,my-mx,a['mut_high']-a['ctrl_high'],a['mut_low']-a['ctrl_low'],
              gap,gapm,gapm-gap,100*b0,100*b1,100*(b1-b0),np.log2(a['cross_F']/a['cross_R']),
              frequency,allocation,100*g0,100*g1,a['mut_ratio']-a['ctrl_ratio']])
    assert aux.shape[1]==len(LEVELS) and np.isfinite(aux).all()
    return np.column_stack([avg[:,1:],aux]),m[0]


def ranges4(values):
    # 4 matched sex-by-batch observations. Chromosome omissions keep the
    # repeated assignment to both P12 screens together.
    assert values.shape[:2]==(4,20)
    mean=values.mean(0)
    v=mean[1:]
    h=t.ppf(.975,18)*np.sqrt(18/19*np.sum((v-v.mean(0))**2,axis=0))
    w=t.ppf(.975,3)*values[:,0].std(axis=0,ddof=1)/2
    return {'estimate':mean[0],'chr_lo':mean[0]-h,'chr_hi':mean[0]+h,'pool_lo':mean[0]-w,'pool_hi':mean[0]+w,
             **dict(zip(PAIRS,values[:,0]))}


def table(store,names,label):
    rows=[];jk=[]
    for key,values in list(store.items()):
        g=key[0]
        for a,b in COMPARE:
            if g==a and (b,*key[1:]) in store:
                other=store[(b,*key[1:])]
                store[a+'_minus_'+b,*key[1:]]={k:values[k]-other[k] for k in values.keys()&other.keys()}
    for (group,method,rule),by in sorted(store.items()):
        if len(by)!=8:continue
        v=np.stack([.5*(by[p,'1']+by[p,'2']) for p in PAIRS])
        stat=ranges4(v)
        for j,k in enumerate(names):
            rows.append(dict(group=group,method=method,rule=rule,measure=k,row=len(jk),**{u:x[j] for u,x in stat.items()}))
            jk.append(v[:,:,j])
    d=pd.DataFrame(rows)
    write(d,TAB/(label+'.tsv.gz'),float_format='%.12g')
    np.savez_compressed(TAB/(label+'_omissions.npz'),estimates=np.stack(jk),pairs=PAIRS)
    return d


def main():
    d,v,n,pct=decode()
    x=matrix(d);tests=masks(x)
    chrom=d.chrom.str[3:].astype('i4').to_numpy()
    record=defaultdict(dict);ordinary=defaultdict(dict)
    counts=[];skip=[];raw=[]
    for depth in [1,3,5]:
        ok=n.min((1,2))>=depth
        for label in SPLITS:
            use=raw_sets(d,label)
            batch=3-int(label[1])
            for group,flag in use.items():
                if depth==5 and group not in ['gain','loss','stable','gain_KR','gain_Aclow','gain_neither_noac']:continue
                valid=ok&flag
                for name,(incl,direction) in tests.items():
                    if name in ['strong_TET','shift'] and group not in ['gain','loss','stable']:continue
                    choose=incl&valid
                    i=np.flatnonzero(choose)
                    allowed=len(i)-np.bincount(chrom[i],minlength=20).max()
                    info=dict(screen=label,group=group,method=name,rule='all'+str(depth),
                              eligible=int((flag&incl).sum()),sites=len(i),lowest=int(allowed))
                    if allowed<MIN_N:
                        skip.append(info)
                        continue
                    key=group,name,info['rule']
                    for sex in ['F','M']:
                        pair=sex+str(batch)
                        j=PAIRS.index(pair)
                        fields=[j,j+4]
                        y=v[i][:,fields]
                        m=n[i][:,fields]
                        stats,nums=summarize_pair(chrom[i],direction[i],x[i],y,m)
                        record[key][pair,label[0]]=stats
                        counts.append(dict(**info,pair=pair,**dict(zip(COLUMNS,nums))))
                        raw.append(dict(**info,pair=pair,**dict(zip([*COLUMNS[1:],*LEVELS],stats[0]))))
                        if name=='all':
                            gap=y[:,:,0]-y[:,:,1]
                            fit=analytic(x[i],np.column_stack([gap,gap[:,1]-gap[:,0]]),chrom[i])
                            np.testing.assert_allclose(fit[:,:,2],fit[:,:,1]-fit[:,:,0],atol=1.e-8)
                            for k,measure in enumerate(['ctrl','mut','difference']):
                                ordinary[group,measure,info['rule']][pair,label[0]]=fit[:,:,k]
            print(depth,label,len(counts),len(skip),flush=True)
    write(pd.DataFrame(skip),TAB/'sides_omitted.tsv')
    write(pd.DataFrame(counts),TAB/'sides_numerators.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(raw),TAB/'sides_observed.tsv.gz',float_format='%.12g')
    summary=table(record,COLUMNS[1:]+LEVELS,'sides')
    regs=table(ordinary,TERMS+['mean'],'side_slopes')
    prior=read(TAB/'effects.tsv.gz')
    for r in regs.query("method=='difference' and measure=='A' and group in @POP").itertuples():
        old=prior[(prior.coverage==r.rule)&(prior.group==r.group)&(prior.term=='A')&
                 (prior.response=='strand_T')&(prior.effect=='mut_minus_ctrl')]
        if len(old):np.testing.assert_allclose(r.estimate,old.value.item(),atol=1.e-8)
    print(summary.query("method in ['strong','aligned','opposed'] and rule=='all3' and measure in @LEVELS").pivot(
           index=['group','method'],columns='measure',values='estimate').round(3).to_string())
    print(regs.query("method=='difference' and measure=='A' and rule=='all3'").round(3).to_string(index=False))


if __name__=='__main__':main()
