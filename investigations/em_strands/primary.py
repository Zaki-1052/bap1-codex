# investigations/em_strands/primary.py
"""Evaluate the pilot model on the panel without learning any new enzyme weights."""
from release import *
sys.path.insert(0,str(DNA))
from paired import strand_profiles
from scipy.stats import t
from itertools import product

TERMS=['intercept','A','B','TM','D1','shift_A','shift_TM']
ENDPOINTS=['strand_T','log_depth_ratio','mean_T','discordance']
POP=['gain','stable','loss','background','gain_both','gain_neither','gain_ac_loss','loss_ac_loss']
COVERAGE=['each1','each3','all1','all3','all5','each1_reported']
PAIR_IDS=['M1','M2','F1','F2']
CONTRASTS=['ctrl','mut','mut_minus_ctrl']


def sets(d,pair):
    # Adult suffix 2 measures the effect if adult suffix 1 supplies
    # the normal trajectory. The early screens are two alternate labels.
    for h in '12':
        label=h+str(3-int(pair[1]))
        for name in POP:
            if name=='background':mask=d.background.to_numpy()
            elif name=='stable':mask=d.background.to_numpy()&d[name+label].to_numpy()
            else:mask=d['tail'].to_numpy()&d[name+label].to_numpy()
            yield name,label,mask


def matrix(frame):
    x=strand_profiles(frame.code.to_numpy())
    z=strand_profiles(frame['shift'].to_numpy())
    return np.column_stack([np.ones(len(x)),x[:,[0,1,2,6]],z[:,[0,2]]])


def analytic(x,y,chrom,check=False):
    assert np.isfinite(x).all() and np.isfinite(y).all()
    assert set(chrom)==set(range(1,20))
    k=x.shape[1]
    loc=chrom.searchsorted(np.arange(1,21))
    assert loc[0]==0 and loc[-1]==len(x) and np.all(np.diff(chrom.astype(int))>=0)
    by=np.stack([x[a:b].T@np.column_stack([x[a:b],y[a:b]]) for a,b in zip(loc[:-1],loc[1:])])
    total=by.sum(0,keepdims=True)
    multi=np.concatenate([total,total-by])
    a=multi[:,:,:k]
    b=multi[:,:,k:]
    assert np.linalg.cond(a).max()<1.e4
    estimates=np.linalg.solve(a,b)
    if check:
        direct=np.linalg.lstsq(x,y,rcond=None)[0]
        np.testing.assert_allclose(direct,estimates[0],atol=1e-8)
    moments=np.column_stack([estimates[0],multi[0,:k,:k]])
    assert np.isfinite(moments).all()
    # Also record unadjusted outcomes. The intercept is a fitted
    # quantity at zero preference, not the mean over observed CpGs.
    return np.concatenate([estimates,multi[:,0:1,k:]/multi[:,0:1,0:1]],axis=1)


def projection(d,v,n,pct):
    x=matrix(d)
    chromosome=d.chrom.str[3:].astype('i4').to_numpy()
    assert PAIRS==PAIR_IDS
    rows=[];by_sample=[];records={}
    for i,pair in enumerate(PAIRS):
        ct,mt=i,i+4
        assert [SAMPLES[j] for j in [ct,mt]]==['ctrl_'+pair,'mut_'+pair]
        for name,screen,screened in sets(d,pair):
            for spec in COVERAGE:
                if spec not in ['each1','each3','all3'] and name not in ['gain','loss','stable']:continue
                params=[]
                for j in [ct,mt]:
                    deep=n[:,j,:].min(axis=1) if spec.startswith('each') else n.min((1,2))
                    cutoff=int(spec[4] if spec.startswith('each') else spec[3])
                    take=screened&(deep>=cutoff)
                    a=v[take,j] if spec!='each1_reported' else pct[take,j]/100.
                    density=n[take,j].astype(float)
                    assert np.isfinite(a).all() and density.min()>=cutoff
                    p,q=a.T
                    positive=p*(100-q)/100.
                    negative=(100-p)*q/100.
                    np.testing.assert_allclose(positive-negative,p-q,atol=1.e-8)
                    y=np.column_stack([p-q,np.log2(density[:,0]/density[:,1]),(p+q)*.5,positive+negative])
                    b=analytic(x[take],y,chromosome[take],check=spec=='each1' and name in ['gain','stable'])
                    params.append(b)
                    hd=dict(group=name,screen=screen,sample=SAMPLES[j],pair=pair,coverage=spec,
                        eligible=int(screened.sum()),measured=int(take.sum()),windows=len(d.loc[take,['chrom','start']].drop_duplicates()),
                        plus_depth=float(density[:,0].mean()),minus_depth=float(density[:,1].mean()))
                    rows.append(hd)
                    for h,event in enumerate(ENDPOINTS):
                        by_sample.append(dict(**hd,response=event,**dict(zip([*TERMS,'mean'],b[0,:,h]))))
                vals=np.stack([params[0],params[1],params[1]-params[0]])
                records[pair,name,spec,screen[0]]=vals
        print('measured',pair,len(records),flush=True)
    write(pd.DataFrame(rows),TAB/'support.tsv.gz')
    write(pd.DataFrame(by_sample),TAB/'pools.tsv.gz',float_format='%.12g')
    return records


def summarize(records):
    rows=[];jack=[]
    for (pair,name,spec,h),v in list(records.items()):
        if name=='gain':
            for other in ['stable','loss']:
                records[pair,'gain_minus_'+other,spec,h]=v-records[pair,other,spec,h]
    for name,spec in sorted({k[1:3] for k in records}):
        vals=np.stack([[records[p,name,spec,h] for h in '12'] for p in PAIRS])
        assert vals.shape==(4,2,3,20,len(TERMS)+1,len(ENDPOINTS))
        v=vals.mean(1)
        avg=v.mean(0)
        omitted=avg[:,1:,:,:]
        centered=omitted-omitted.mean(1,keepdims=True)
        width=t.ppf(.975,18)*np.sqrt(18/19*(centered**2).sum(1))
        between=t.ppf(.975,3)*v[:,:,0].std(axis=0,ddof=1)/2
        for i,c in enumerate(CONTRASTS):
            for j,key in enumerate([*TERMS,'mean']):
                for k,res in enumerate(ENDPOINTS):
                    o=avg[i,0,j,k]
                    h=width[i,j,k]
                    w=between[i,j,k]
                    per=v[:,i,0,j,k]
                    loo=(per.sum()-per)/3
                    rows.append(dict(group=name,coverage=spec,effect=c,response=res,term=key,index=len(jack),
                        value=o,genome_lo=o-h,genome_hi=o+h,pool_lo=o-w,pool_hi=o+w,
                        loo_min=loo.min(),loo_max=loo.max(),negative=(per<0).sum(),**dict(zip(PAIRS,per))))
                    jack.append(v[:,i,:,j,k])
    results=pd.DataFrame(rows)
    write(results,TAB/'effects.tsv.gz',float_format='%.12g')
    np.savez_compressed(TAB/'omissions.npz',estimates=np.stack(jack),pairs=PAIRS)
    print(results.query("group in ['gain','stable','gain_minus_stable','loss'] and coverage=='each1' and response=='strand_T' and term=='A'").round(4).to_string(index=False))
    print(results.query("group=='gain' and effect=='mut_minus_ctrl' and response=='strand_T' and term in ['A','shift_A','TM']").round(4).to_string(index=False))


if __name__=='__main__':
    d,v,n,pct=decode()
    assert n.max()<10000
    summarize(projection(d,v,n,pct))
