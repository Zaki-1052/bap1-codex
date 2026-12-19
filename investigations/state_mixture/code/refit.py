# investigations/state_mixture/code/refit.py
"""Rebalance the target groups and reselect age markers after each chromosome omission."""
from common import *
from panels import read_panels,eligible
from effects import stat,chromosome_jackknife
from model import PAIR_TARGETS,HELDOUT
from weighting import balance,derive
from age_direct import balance_direct
from age import tails


def fit_age(p,t,ii):
    early = ['P04diff','P07diff']
    late = ['P14diff']
    score = (p[early].to_numpy().mean(1)+.25)/(p[late].to_numpy().mean(1)+.25)
    a,b = tails(ii,score)
    wa,wb,info = balance_direct(p,t,None,a,b,early,late,True)
    return a,b,wa,wb,info


def ring_influence(data,x,i,j,wi,wj,r,m):
    link = m[m['mode'].eq('main')&m['source'].eq('ring')&m.kept&m.split.eq('11')].set_index('cre')
    assert link.index.is_unique
    outcomes = []
    reference = stat(np.log2((wi@data[i])/(wj@data[j])),exact=False)['effect']
    for h,w,g,c,sign in [(i,wi,j,wj,1),(j,wj,i,wi,-1)]:
        a,b = w@data[h],c@data[g]
        other = (a[None,:]-w[:,None]*data[h])/(1-w[:,None])
        estimates = stat(sign*np.log2(other/b),exact=False)['effect']
        for loc,k in enumerate(h):
            orig = r.loc[link.loc[k,'row']]
            assert orig.chrom==x.chrom.iloc[k]
            outcomes.append(dict(group=orig.group,chrom=orig.chrom,center=orig.center,
                 nearest=orig.nearest_name,distal=orig.distal,cre_order=x.order.iloc[k],
                 cre_center=x.center.iloc[k],weight=w[loc],without=estimates[loc],
                 change_on_removal=estimates[loc]-reference,
                 control_share=np.mean((w[loc]*data[k]/a)[~BULK]),
                 mutant_share=np.mean((w[loc]*data[k]/a)[BULK])))
    return pd.DataFrame(outcomes)


def run():
    x = positions()
    _,anchor = eligible(x,'main')
    raw = bulk_counts()
    p = read_panels()
    subsets = p[p['mode'].eq('main')&p.split.eq('11')].set_index('name').ordered_ids.to_dict()
    prior = readtab(OUT/'match_reference.tsv.gz')
    direct = readtab(OUT/'age_direct.tsv.gz')
    _,r = tables()
    m = parquet(OUT/'source_mapping.parquet')
    scores,areas,profiles = [],[],[]
    for train in ['F','M','both']:
        counts = {s:normal_counts(x,s) for s in set([train,HELDOUT[train]])}
        normal,scaled,tech,_ = derive(counts,x,anchor,raw)
        q,v = normal[train],normal[HELDOUT[train]]
        tests = PAIR_TARGETS[:3]+([('direct','comparison')] if train!='both' else [])
        for left,right in tests:
            checks = []
            for name in ['none',*AUTO]:
                keep = x.chrom.ne(name).to_numpy()
                if left=='direct':
                    a,b,wa,wb,info = fit_age(q,tech,np.flatnonzero(anchor&keep))
                    baseline = direct.query("train==@train and region=='main' and group=='P04P07diff' and "
                                            "rule=='main' and assay=='end' and bulk_test=='all'").effect.item()
                else:
                    a,b = [subsets[s][keep[subsets[s]]] for s in [left,right]]
                    wa,wb,info = balance(q.iloc[a].to_numpy(),q.iloc[b].to_numpy(),'overlap')
                    baseline = prior[(prior.train==train)&(prior.group==left)&(prior.comparison==right)&
                               (prior.assay=='end')&(prior['context']=='reference')&(prior.classes=='states')].effect.item()
                z = np.log2((wa@raw[a])/(wb@raw[b]))
                fit = stat(z)
                profile = np.log2((wa@v.iloc[a].to_numpy())/(wb@v.iloc[b].to_numpy()))
                if name=='none':
                    np.testing.assert_allclose(fit['effect'],baseline,atol=2.e-7)
                    if left=='R_gain':
                        profiles.append(ring_influence(raw,x,a,b,wa,wb,r,m).assign(train=train))
                else:
                    checks.append(fit['effect'])
                areas.append(dict(arm=train,group=left,comparison=right,omitted=name,n_a=len(a),n_b=len(b),
                                  **fit,**info,**dict(zip(STATES,profile))))
            summary = chromosome_jackknife(baseline,checks)
            scores.append(dict(arm=train,group=left,comparison=right,effect=baseline,**summary))
            print(train,left,round(float(baseline),4),round(summary['omit_min'],4),round(summary['omit_max'],4),flush=True)
    write(pd.DataFrame(areas),'refit_omissions.tsv.gz')
    write(pd.DataFrame(scores),'refit.tsv')
    result = pd.concat(profiles,ignore_index=True)
    write(result,'ring_influence.tsv.gz')
    for arm,sub in result.groupby('train'):
        print(arm,sub.iloc[np.argsort(-sub.change_on_removal.abs().to_numpy())[:5]].round(4).to_string(index=False))


if __name__=='__main__':
    run()
