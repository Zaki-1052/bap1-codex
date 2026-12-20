# investigations/discordance/code/dynamic_range.py
"""Compare odds and fractions, then compare CGs matched within loci using disjoint controls."""
from estimate import *
from scipy.special import logit

def trim(q):
    return q.loc[(q['mask'].isin(['main','distal']))&q.spec.eq('group')&q.model.eq('control')].copy()

def interpretable(w):
    # Screen w{p}{a}F evaluates F(a=other) and w{p}{a}M evaluates M(a=other).
    # Adapt new design to this single-outcome convention for transparency.
    rep=w.copy()
    rep['mark_fold']=rep.fold%2
    rep['sex']=rep.fold//2
    return rep

def stack_rows(q):
    return pd.concat([q.assign(mark_fold=q.fold,sex=0),q.assign(mark_fold=q.fold,sex=1,fold=q.fold+2)],ignore_index=True)

def odds(r,w):
    k,v,m=score_matrix(w,r)
    output=[]
    for zone in ['core','mid','outer']:
        x=dna_table(zone)
        fields=[f'T{i}' for i in range(8,16)]
        data=calc(v,m,x[fields])
        a=np.stack([data[t] for t in fields],axis=2)
        cidx=1-k.fold.to_numpy()%2+2*(k.fold.to_numpy()//2)
        ii=np.arange(len(k))
        ctrl=a[ii,:,cidx]
        mut=a[ii,:,cidx+4]
        assert 0<np.min([ctrl,mut]) and np.max([ctrl,mut])<100
        logs=(logit(mut/100)-logit(ctrl/100))/np.log(2)
        out=pd.concat([k,pd.DataFrame(logs,columns=['lo'+str(i) for i in range(20)])],axis=1)
        out['T']=mut[:,0]-ctrl[:,0]
        out['ctrl']=ctrl[:,0]
        out['mut']=mut[:,0]
        out['zone']=zone
        output.append(out)
    return pd.concat(output,ignore_index=True)

def pairs(x,r,w):
    # One score_matrix row per rotation, group and held-out DNA observation.
    pairs=[]
    col=['T','H','C','CH']
    keys=[a+s for a in col for s in ['x','y']]
    groups={}
    for j in [0,1]:
        sub=w[w.sex.eq(j)]
        for f in [0,1]:
            k,v,den=score_matrix(sub[sub.mark_fold.eq(f)],r)
            groups[j,f]=(k,v,den)
    for (pair,fold),y in x.groupby(['pair','fold']):
        full=y[y.strata.eq('all')].set_index('row').loc[r.index]
        for label,d in y.groupby('strata'):
            frame=d.set_index('row').loc[r.index]
            for j in range(2):
                k,v,den=groups[j,fold]
                vv={}
                for source,tag in [(frame,'matched'),(full,'original')]:
                    for term in keys:
                        num=term[0:-1]+str(j)+term[-1]
                        vv[tag+'_'+term]=source[num].to_numpy()
                eligible=frame.mass.to_numpy()>0
                vv['one']=np.ones(len(eligible))
                vv['support']=frame.mass.to_numpy()
                arr=np.column_stack(list(vv.values()))*eligible[:,None]
                ans=(v@arr).reshape(len(k),19,-1)
                total=ans.sum(axis=1,keepdims=True)
                q=np.concatenate([total,total-ans],axis=1)
                den=q[:,:,list(vv).index('one')]
                assert den.min()>.001
                q=q/den[:,:,None]
                co={'retained':den[:,0],'support':q[:,0,list(vv).index('support')]}
                for tag in ['matched','original']:
                    for term in col:
                        a=q[:,:,list(vv).index(tag+'_'+term+'x')]
                        b=q[:,:,list(vv).index(tag+'_'+term+'y')]
                        co[tag+'_'+term+'x']=a[:,0]
                        co[tag+'_'+term+'y']=b[:,0]
                        if term=='T':
                            for m in range(20):co[tag+str(m)]=(a-b)[:,m]
                pairs.append(pd.concat([k.assign(pair=pair,strata=label),pd.DataFrame(co)],axis=1))
    return pd.concat(pairs,ignore_index=True)

def gaps(tab,keys,metrics):
    out=[]
    for levels,z in tab.groupby(SUB+keys):
        values=z.groupby('group')[list(metrics)].mean()
        sizes=z.groupby('group').size()
        assert sizes.nunique()==1
        compare={k:{k:1} for k in values.index}
        for name,pick in {**CONTRASTS,**WINCON}.items():
            if set(pick)<=set(values.index):compare[name]=pick
        for k,terms in compare.items():
            v=sum(coef*values.loc[j] for j,coef in terms.items())
            d=dict(zip(SUB+keys,levels,strict=True))
            d['contrast']=k
            for metric in metrics:
                if metric[-1].isdigit():continue
                d[metric]=v[metric]
            for stem in (['lo'] if 'zone' in keys else ['original','matched']):
                t=v[[stem+str(i) for i in range(20)]].to_numpy()
                half=2.100922*np.sqrt(18)*np.std(t[1:])
                d[stem+'_change']=t[0]
                d[stem+'_lower']=t[0]-half
                d[stem+'_upper']=t[0]+half
            # "retained" and "support" concern each group, not contrasts.
            if len(terms)>1:
                for f in ['retained','support']:d.pop(f,None)
            out.append(d)
    return pd.DataFrame(out)

def main():
    r,d,w=read_designs()
    combined=pd.concat([stack_rows(trim(d)),interpretable(w)],ignore_index=True)
    den=odds(r,combined)
    o=gaps(den,['zone'],[x for x in den if x not in LABELS+['zone']])
    write(o,TAB/'odds.tsv')
    print(o[(o['mask'].eq('main')&o.contrast.isin(['U_vs_neither','both_vs_A','A_vs_U','A_vs_neither']))|
            (o.spec=='raw_U')].round(3).to_string(index=False))
    x=pd.read_parquet(TAB/'cg_pairs.parquet')
    a=pairs(x,r,combined)
    a.to_parquet(TAB/'cg_pair_profiles.parquet',index=False)
    t=gaps(a,['pair','strata'],[x for x in a if x not in LABELS+['pair','strata']])
    ref=read(TAB/'effects.tsv.gz').query("outcome=='adult_T'")
    orig=t[t.strata.eq('all')].copy()
    orig['zone']=orig.pair.str.replace('_','_minus_')
    orig=orig.rename(columns={'contrast':'comparison'}).merge(ref,on=SUB+['comparison','zone'],validate='one_to_one')
    assert len(orig)==sum(t.strata.eq('all'))
    np.testing.assert_allclose(orig.matched_change,orig.effect,atol=1.e-6)
    write(t,TAB/'dynamic_range.tsv')
    base=t.loc[t.pair.isin(['core_mid','core_outer'])&(
        ((t['mask']=='main')&t.contrast.isin(['U','A','U_vs_neither','both_vs_A','A_vs_U']))|
        ((t.spec=='raw_U')&t.contrast.isin(['KR','Ac','KR_vs_Ac'])))]
    report=base[['mask','contrast','pair','strata','retained','original_change','matched_change','matched_lower','matched_upper']].copy()
    report['Tcontrol_gap']=base.matched_Cx-base.matched_Cy
    print(report.round(3).to_string(index=False))
if __name__=='__main__':main()
