# investigations/em_strands/empirical.py
"""Orient strand differences on an observed age response in other mice.

A different external age pair tests the direction, and labels of
genotype, sequence and modification never choose the strand.
"""
from primary import *
from sides import raw_sets
from partners import proportions,reference
from collections import defaultdict

GROUPS=['gain','stable','loss','background','gain_KR','gain_Aclow','gain_neither_noac']
POPS=['any','age20','age40','one_side','age20_both','age20_neither']
OUTCOMES=['discover_young','discover_old','test_young','test_old','E_control','E_mutant',
          'E_control_M','E_mutant_M','E_control_F','E_mutant_F','test_young_H','test_old_H','nanopore',
          'Li_control','Li_mutant']
DELTA={'discovery':(0,1),'age':(2,3),'Bap1':(4,5),'Bap1_M':(6,7),'Bap1_F':(8,9),'ageH':(10,11),
       'Dnmt3a':(13,14)}
FIELDS=['larger','other','gap','mean']


def prepare():
    d,em,n,p=decode()
    q=reference()
    w,nd=proportions(q['WGBS'])
    h,nh=proportions(q['TAB'])
    l,nl=proportions(q['Li39'])
    t=q['nano'].reshape(len(w),2,2,2,-1)
    call=t[...,:3].sum(-1)
    c=t.sum(2,dtype=float)
    approved=call.min((1,2,3))>=5
    t=np.divide(100.*c[...,:2].sum(-1),c[...,:3].sum(-1),where=c[...,:3].sum(-1)>0,
         out=np.full(c.shape[:3],np.nan)).mean(1)
    base=(n.min((1,2))>=3)&q['same_mm9']
    levels={'standard':base&(nd.min((1,2))>=3),'any_He':base&(nd.min((1,2))>=1),
           'deep':base&(nd.min((1,2))>=5),
           'other':base&(nd.min((1,2))>=3)&(nh.min((1,2))>=3)&(nl.min((1,2))>=3)&approved}
    return d,em,w,h,l,t,levels


def outputs(em,w,h,li,t,batch,a,b):
    i,j=a,2+b
    m,f=batch-1,batch+1
    control=.5*(em[:,m]+em[:,f])
    mutant=.5*(em[:,m+4]+em[:,f+4])
    assert PAIRS[m]=='M'+str(batch) and PAIRS[f]=='F'+str(batch)
    return np.stack([w[:,i],w[:,j],w[:,1-i],w[:,5-j],control,mutant,
         em[:,m],em[:,m+4],em[:,f],em[:,f+4],h[:,1-i],h[:,5-j],t,
         li[:,:2].mean(1),li[:,2:].mean(1)],1)


def classes(y):
    direction=y[:,1]-y[:,0]
    gap=direction[:,0]-direction[:,1]
    side=(gap<0).astype(int)
    hi=direction.max(1)
    lo=direction.min(1)
    strong=abs(gap)>=20.-1.e-7
    both=strong&(lo>0.)
    neither=strong&(hi<0.)
    return side,{'any':abs(gap)>1.e-7,'age20':strong,'age40':abs(gap)>=40.-1.e-7,
          'one_side':(hi>=20-1.e-7)&(abs(lo)<=10+1.e-7),'age20_both':both,'age20_neither':neither}


def measures(original,idx,side,scores,detail):
    # The directional sign always comes from the external age measurement.
    y=original[idx] if detail else original[idx,:10]
    which=side[idx]
    assert np.isfinite(y).all()
    rid=np.arange(len(idx))
    first,other=y[rid,:,which],y[rid,:,1-which]
    a=np.stack([first,other,first-other,(first+other)/2],axis=-1)
    keep=list(OUTCOMES[:y.shape[1]])
    estimates={k:a[:,i,:] for i,k in enumerate(keep)}
    for key,(i,j) in DELTA.items():
        if j<y.shape[1]:estimates[key]=a[:,j]-a[:,i]
    np.testing.assert_allclose(estimates['Bap1'],.5*(estimates['Bap1_M']+estimates['Bap1_F']),atol=1.e-8)
    assert (estimates['discovery'][:,2]>0).all()
    names=[k+'_'+t for k in estimates for t in FIELDS]
    forward=1.-which
    orientation=2*forward-1
    out=np.column_stack([*estimates.values(),forward,scores[idx,1:]*orientation[:,None]])
    names.extend(['larger_is_plus',*TERMS[1:]])
    assert out.shape==(len(idx),len(names))
    return out,names


def mean_by_chrom(values,chrom):
    rows=np.column_stack([np.bincount(chrom-1,weights=h,minlength=19) for h in values.T])
    counts=np.bincount(chrom-1,minlength=19)
    assert counts.sum()==len(chrom)
    num=rows.sum(0,keepdims=True)
    total=counts.sum()
    return np.concatenate([num/total,(num-rows)/(total-counts[:,None])])


def summarize(by,names):
    rows=[]
    for (support,group,rule),results in by.items():
        if len(results)!=16:continue
        design=np.stack([results[pair,screen] for pair in ['00','01','10','11'] for screen in SPLITS])
        v=design.mean(0)
        w=t.ppf(.975,18)*np.sqrt(18)*v[1:].std(0)
        for j,label in enumerate(names[support]):
            ages=design[:,0,j].reshape(4,4)
            rows.append(dict(support=support,group=group,rule=rule,measure=label,value=v[0,j],
                lo=v[0,j]-w[j],hi=v[0,j]+w[j],smallest=ages.min(),largest=ages.max(),
                **dict(zip(['discovery_11','discovery_12','discovery_21','discovery_22'],ages.mean(1)))))
    return pd.DataFrame(rows)


def main():
    d,v,w,h,li,t,levels=prepare()
    scores=matrix(d)
    chrom=d.chrom.str[3:].astype('i8').values
    all_sets={k:raw_sets(d,k) for k in SPLITS}
    by=defaultdict(dict);raw=[];skip=[];names={}
    for screen in SPLITS:
        batch=3-int(screen[1])
        for a,b in product([0,1],repeat=2):
            pair=str(a)+str(b)
            y=outputs(v,w,h,li,t,batch,a,b)
            side,choices=classes(y)
            for support,ok in levels.items():
                for group in GROUPS:
                    if support in ['deep','any_He'] and group not in ['gain','stable','loss']:continue
                    selected=ok&all_sets[screen][group]
                    for rule,include in choices.items():
                        if group not in ['gain','loss','stable'] and rule not in ['age20','one_side']:continue
                        if rule in ['age20_both','age20_neither'] and support!='standard':continue
                        idx=np.flatnonzero(selected&include)
                        details=dict(screen=screen,batch=batch,age_pair=pair,support=support,
                                     group=group,rule=rule,n=len(idx),base_n=int(selected.sum()))
                        if len(idx)-np.bincount(chrom[idx],minlength=20).max()<100:
                            skip.append(details)
                            continue
                        values,fields=measures(y,idx,side,scores,support=='other')
                        z=mean_by_chrom(values,chrom[idx])
                        assert names.setdefault(support,fields)==fields
                        raw.append(dict(**details,**dict(zip(fields,z[0]))))
                        by[support,group,rule][pair,screen]=z
            print(screen,pair,len(raw),len(skip),flush=True)
    s=summarize(by,names)
    write(pd.DataFrame(raw),TAB/'empirical_screens.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(skip),TAB/'empirical_missing.tsv')
    write(s,TAB/'empirical.tsv.gz',float_format='%.12g')
    print(s.query("support=='standard' and measure in ['discovery_gap','age_gap','age_larger','age_other','Bap1_larger','Bap1_other','Bap1_gap','Bap1_mean','A']").pivot(
          index=['group','rule'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':main()
