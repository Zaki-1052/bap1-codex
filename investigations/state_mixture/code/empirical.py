# investigations/state_mixture/code/empirical.py
"""Exchange control ATAC signal for an earlier profile without deconvolving the control."""
from feasible import *
from bounds import arithmetic_pseudovalues
from exchanges import solve
from weighting import single_collection

ILLUSTRATIVE = [
    ('pair/P14diff_vs_P63mat','pair/P63mat_vs_P14diff'),
    ('pair/P14mat_vs_P63mat','pair/P63mat_vs_P14mat'),
    ('pair/P07mat_vs_P63mat','pair/P63mat_vs_P07mat'),
    ('pair/P07pro_vs_P63mat','pair/P63mat_vs_P07pro'),
    *PAIR_TARGETS]


def fit_data(spec,scope):
    d,v = records(spec)
    if scope=='all':
        base = d.base.to_numpy()
        z = arithmetic_pseudovalues(v)
        delta = stat(z,exact=False)
        df = 9
    else:
        k = list(DAYS).index(scope)
        base = v[:,(BATCH!=k)&~BULK].mean(1)
        z = np.zeros_like(v)
        for condition in [False,True]:
            use = (BATCH==k)&(BULK==condition)
            mu = v[:,use].mean(1,keepdims=True)
            z[:,use] = np.log2(mu)+(v[:,use]/mu-1.)/np.log(2.)
        old,new = [z[:,(BATCH==k)&(BULK==g)] for g in [False,True]]
        delta = dict(effect=new.mean(1)-old.mean(1),se=np.sqrt((old.var(1,ddof=1)+new.var(1,ddof=1))/3.))
        df = 4
    assert base.min()>0
    d['input_control']=base
    d['effect']=delta['effect']
    d['se']=delta['se']
    stats = {}
    for a,b in ILLUSTRATIVE:
        i,j = d.index.get_indexer([a,b])
        assert i>=0 and j>=0
        if scope=='all':
            stats[a,b] = stat(z[i]-z[j],exact=False)
        else:
            stats[a,b] = single_collection(z[i]-z[j],scope)
        np.testing.assert_allclose(stats[a,b]['effect'],d.effect.iloc[i]-d.effect.iloc[j],atol=1.e-9)
    return d,stats,df


def membership(names,key):
    if key=='noncontrol':
        return np.array([s!='input_control' for s in names],float)
    return state_mask(names,key)


def run():
    validate()
    point,limits,forecast,diagnostics = [],[],[],[]
    for arm in ['F','M','both']:
        for scope in ['all','March','July']:
            config = Spec(train=arm,reference=HELDOUT[arm])
            d,stats,df = fit_data(config,scope)
            meta = dict(train=arm,reference=config.reference,bulk_test=scope)
            for (a,b),observed in stats.items():
                c = np.r_[1.,np.zeros(len(STATES))]
                profiles = d.loc[[a,b],['input_control',*STATES]].to_numpy()
                for k,donor in enumerate(STATES,1):
                    if donor==GC:continue
                    ans = solve(c,0,k,profiles,observed['effect'],observed['lo'],observed['hi'])
                    point.append(dict(**meta,a=a,b=b,donor=donor,effect=observed['effect'],lo=observed['lo'],
                                      hi=observed['hi'],**ans))
            for label in ['states','fine_bg']:
                # Unknown normal bulk effects are common scalar across panels. The input ATAC
                # profile is observed in controls. A convex replacement can include that template.
                names = ['input_control',*class_names(label)]
                marker = d[d.kind!='target']
                p = marker[names].to_numpy()/marker.input_control.to_numpy()[:,None]
                fit = System(marker,names,rule='point')
                fit.const = np.stack([np.r_[0.,np.ones(len(names)-1),fit.z]])
                for rule,pad in [('marginal',.05),('simultaneous',0.),('simultaneous',.15)]:
                    width = t.ppf(1.-.025/(len(marker) if rule=='simultaneous' else 1),df)
                    fit.u = width*marker.se.to_numpy()
                    a = fit.coefficients(pad)
                    accepted = fit.sample(pad) is not None
                    desc = dict(**meta,classes=label,rule=rule,slack=pad)
                    diagnostics.append(dict(**desc,accepted=accepted))
                    if not accepted:continue
                    for goal in ['noncontrol','earlier','P14diff','P14mat','early','other']:
                        f = membership(names,goal)
                        v = np.r_[fit.z,f]
                        low = lp(a,v,fit.norm_m,maximize=False)
                        high = lp(a,v,fit.norm_m,maximize=True)
                        for sol in [low,high]:
                            fit.check(sol,pad)
                        limits.append(dict(**desc,goal=goal,low=v@low,high=v@high))
                    for h,k in PAIR_TARGETS:
                        r,s = d.loc[[h,k],names].to_numpy()
                        # Input_control is the only positive entry permitted in the old profile.
                        f,g = np.r_[fit.z,r],np.r_[fit.z,s]
                        low = lp(a,f,g,maximize=False)
                        high = lp(a,f,g,maximize=True)
                        for sol in [low,high]:
                            fit.check(sol,pad)
                        q = stats[h,k]
                        forecast.append(dict(**desc,group=h,comparison=k,effect=q['effect'],
                                      lo=q['lo'],hi=q['hi'],pred_min=np.log2((f@low)/(r[0]/s[0])),
                                      pred_max=np.log2((f@high)/(r[0]/s[0]))))
    tab = pd.DataFrame(point)
    bound = pd.DataFrame(limits)
    y = pd.DataFrame(forecast)
    write(tab,'control_exchange.tsv.gz')
    write(bound,'control_limits.tsv')
    write(y,'control_predictions.tsv')
    write(pd.DataFrame(diagnostics),'control_feasibility.tsv')
    print(tab.query("train=='F' and donor in ['P14mat','P14diff'] and "
                  "a in ['R_gain','G_both','L_acloss','pair/P14diff_vs_P63mat','pair/P14mat_vs_P63mat']")[[
             'bulk_test','a','donor','effect','q_point','q_min','q_max']].round(3).to_string(index=False))
    print(bound.query("classes=='states' and rule=='simultaneous' and slack==0.").pivot(
          index=['train','bulk_test'],columns='goal',values='high').round(3).to_string())
    print(y.query("classes=='states' and rule=='simultaneous' and slack==0. and bulk_test=='all'")[[
          'train','group','comparison','effect','lo','hi','pred_min','pred_max']].round(3).to_string(index=False))


if __name__=='__main__':
    run()
