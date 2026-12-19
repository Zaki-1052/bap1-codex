# investigations/polycomb/code/side_sites.py
"""Quantify direction and heterogeneity at individual paired genomic windows."""
from side_response import *
from side_inference import signals

def nominate():
    d,unused,k36=prepare(matched('primary'))
    ledger=[]
    audit=read(TAB/'side_support.tsv.gz').query("driver=='k36me2' and model=='local' and frac==.25")
    labels={num:tuple(','.join(map(str,ix+1)) for ix in p) for num,p in enumerate(pairs('balanced'))}
    demo=[n for n,g in labels.items() if g==('2,5','3,6','1,4')]
    assert len(demo)==1
    for r in REGIONS:
        for j,choose,base,check in split_di(k36[r]):
            w,info=assign(d,r,'k36me2',[(j,choose,base,check)],'local')
            prev=audit[audit.region.eq(r)&audit.split.eq(j)].iloc[0]
            assert info[0]['supported'] and prev.supported
            for name in ['cut','score','holdout','adult','early']:
                np.testing.assert_allclose(info[0][name],prev[name],atol=1e-7)
            ix=abs(choose)>=info[0]['cut']
            sign=np.sign(choose[ix])
            assert ix.sum()==1110 and np.all(w[~ix]==0)
            assert (sign!=0).all()
            ref=d.loc[ix,['landmark','chrom','center','held','relative_new']].copy()
            a,b,c=labels[j]
            ledger.append(ref.assign(region=r,split=j,example=(j==demo[0]),select=a,balance=b,verify=c,orientation=sign.astype(int),
                                 weight=w[ix].sum(axis=1),chosen=choose[ix]*sign,validation=check[ix]*sign))
    all_records=pd.concat(ledger,ignore_index=True)
    print(all_records.groupby(['region','example']).size())
    print('illustration',demo[0],labels[demo[0]])
    write(all_records,TAB/'side_nomination.tsv.gz',float_format='%.10g')

def table(z,values,conditions):
    form=[]
    # Outcome split follows public replicate IDs. If either estimate is zero,
    # or the two estimates disagree, record neither concordant direction.
    w=z.weight.to_numpy()
    orient=z.orientation.to_numpy()
    vals={}
    for age,idx in [('early',np.arange(8)),('adult',np.arange(8,16))]:
        y=values[:,idx]*orient[:,None]
        signs=np.array(conditions)[idx]
        assert (signs==['ctrl']*4+['mut']*4).all()
        prior=y[:,:4];later=y[:,4:]
        pairs=later-prior
        halves=pairs.reshape(len(y),2,2).mean(axis=2)
        diff=pairs.mean(axis=1)
        both_down=(halves<0).all(axis=1)
        both_up=(halves>0).all(axis=1)
        vals[age+'_d']=diff
        vals[age+'_A']=halves[:,0]; vals[age+'_B']=halves[:,1]
        valid=z.validation.to_numpy()>0
        common=dict(age=age,chosen=z.chosen.mean(),chosen_weighted=w@z.chosen,held=z.validation.mean(),
                    held_weighted=w@z.validation,held_positive=valid.sum(),held_negative=(z.validation<0).sum())
        for group,i in [('all',np.ones(len(y),bool)),('K36_confirmed',valid),('K36_not_confirmed',~valid)]:
            if not i.any():continue
            ss=w[i]/w[i].sum()
            a=diff[i]
            stats=dict(subset=group,n=i.sum(),n_chrom=z.chrom[i].nunique(),ess=1/(ss@ss),mean=a.mean(),
               median=np.median(a),q10=np.quantile(a,.1),q90=np.quantile(a,.9),
               signed_negative=(a<0).sum(),signed_positive=(a>0).sum(),signed_zero=(a==0).sum(),
               negative_halves=both_down[i].sum(),positive_halves=both_up[i].sum(),other_halves=(~(both_down[i]|both_up[i])).sum(),
               all_pairs_negative=(pairs[i]<0).all(axis=1).sum(),all_pairs_positive=(pairs[i]>0).all(axis=1).sum(),
               weighted_mean=ss@a,weighted_negative=ss@(a<0),weighted_negative_halves=ss@both_down[i],
               weighted_positive_halves=ss@both_up[i],weighted_positive=ss@(a>0))
            form.append(dict(**common,**stats))
    signs=vals['adult_d']-vals['early_d']
    for q in form:q['n_stronger_adult_all_selected']=int((signs<0).sum())
    return form,vals

def summarize(method):
    d=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center','held']]
    z=read(TAB/'side_nomination.tsv.gz')
    reports=[];example=[];details=[]
    mapping=pd.Series(d.index,index=d.landmark)
    for mode,ids,panel,pc in signals(method,d):
        if mode not in ['plot','map30','unique','mono']:continue
        for (r,j),g in z.groupby(['region','split']):
            idx=mapping.loc[g.landmark].to_numpy()
            h=panel[r,'right'][idx];l=panel[r,'left'][idx]
            change=np.log2(pc+h)-np.log2(pc+l)
            conditions=['ctrl']*4+['mut']*4
            rows,slopes=table(g,change,conditions*2)
            for row in rows:reports.append(dict(region=r,split=j,mode=mode,example=g.example.iloc[0],**row))
            if g.example.iloc[0]:example.append(g.assign(mode=mode,**slopes))
            if mode in ['map30','plot']:
                keep=(slopes['adult_A']<0)&(slopes['adult_B']<0)
                contra=(slopes['adult_A']>0)&(slopes['adult_B']>0)
                details.append(pd.DataFrame(dict(region=r,mode=mode,landmark=g.landmark,split=j,
                                    orientation=g.orientation,estimated=slopes['adult_d'],consistent=keep,reversed=contra)))
    q=pd.DataFrame(reports);e=pd.concat(example,ignore_index=True)
    write(q,TAB/f'side_{method}_occurrence.tsv.gz')
    write(e,TAB/f'side_{method}_example.tsv.gz')
    u=pd.concat(details,ignore_index=True)
    totals=u.groupby(['mode','region','landmark']).agg(n=('split','size'),higher_right=('orientation',lambda a:int((a>0).sum())),
                    consistent=('consistent','sum'),opposite=('reversed','sum'),average=('estimated','mean')).reset_index()
    write(totals,TAB/f'side_{method}_repeatability.tsv.gz')
    show=q.query("example and subset=='all' and mode in ['plot','map30']")
    print(show[['mode','region','split','age','held_positive','n','signed_negative','signed_positive','negative_halves','positive_halves','other_halves','weighted_mean']].round(4).to_string(index=False))
    print(q.query("age=='adult' and subset=='all'").groupby(['mode','region'])[['held_positive','signed_negative','negative_halves','positive_halves']].agg(['min','median','max']).to_string())
    if method=='plot':
        prior=read(TAB/'side_support.tsv.gz').query("driver=='k36me2' and frac==.25 and model=='local'")
        m=q.query("subset=='all'").merge(prior,on=['region','split'],validate='m:1')
        expected=np.where(m.age=='adult',m.adult,m.early)
        np.testing.assert_allclose(m.weighted_mean,expected,atol=1e-6)

if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('stage',choices=['nominate','plot','raw'])
    t0=args.parse_args().stage
    if t0=='nominate':nominate()
    else:summarize(t0)
