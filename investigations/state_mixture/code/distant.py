# investigations/state_mixture/code/distant.py
"""Can the distant age marker ratios alone be accounted for by one normal mixture shift?"""
from paired_lp import *
from age import STEPS
from panels import eligible


def distant_panel(train,classes):
    spec = Spec(train=train,reference=HELDOUT[train])
    r,y,names = raw_data(spec,classes)
    x = positions()
    _,anchor = eligible(x,'main')
    normal = normal_counts(x,spec.reference,True)
    normal = normal/normal[anchor].mean(0)
    normal['uniform']=1.
    raw = bulk_counts()
    raw = raw/raw[anchor].mean(0)
    pairs = []
    def record(label,ii,jj,wa,wb):
        left,right = 'age/'+label+'_A','age/'+label+'_B'
        for ids,w,key in [(ii,wa,left),(jj,wb,right)]:
            assert anchor[ids].all() and np.isclose(w.sum(),1.)
            added.append(w@normal.iloc[ids][classes].to_numpy())
            measured.append(w@raw[ids])
            names.append(key)
        pairs.append((left,right))
    added,measured = [],[]
    selected = readtab(OUT/'age_markers.tsv.gz')
    weights = parquet(OUT/'age_weights.parquet').set_index('fit')
    for age in STEPS:
        v = selected[(selected.train==train)&(selected.assay=='end')&(selected.method=='conditional')&
                     (selected.bulk_test=='all')&(selected.subset=='all')&(selected.step==age)]
        item = weights.loc[v.fit.item()]
        record(age,item.a,item.b,item.wa,item.wb)
    direct = readtab(OUT/'age_direct.tsv.gz')
    w = parquet(OUT/'age_direct_weights.parquet').set_index('fit_id')
    for age in ['P04P07diff','P04P07mat']:
        v = direct[(direct.train==train)&(direct.assay=='end')&(direct.rule=='main')&
                   (direct.bulk_test=='all')&(direct.region=='main')&(direct.group==age)]
        u = w.loc[v.fit_id.item()]
        record('direct_'+age,u.i,u.j,u.wi,u.wj)
    assert len(pairs)==7
    return np.vstack([r,*added]),np.vstack([y,*measured]),names,pairs


def run():
    summaries,duals,history,outer=[],[],[],[]
    validate()
    for arm in ['F','M']:
        for kind in ['states','fine_bg']:
            classes = class_names(kind)
            r,y,keys,age = distant_panel(arm,classes)
            for origin in ['free','dominant']:
                for scope,pairs in [('new',age),('distant',markers()+age)]:
                    meta = dict(train=arm,test=HELDOUT[arm],classes=kind,origin=origin,scope=scope)
                    summary,cert,table,assignment = solve(r,y,keys,pairs,classes,origin,'simultaneous')
                    summaries.append(dict(**meta,**summary))
                    duals.extend([{**meta,**a} for a in cert])
                    history.append(table.assign(**meta))
                    outer.extend([{**meta,**a} for a in assignment])
                    print(meta,'gap',round(summary['extra_hi'],4),flush=True)
    write(pd.DataFrame(summaries),'distant.tsv')
    if duals:
        write(pd.DataFrame(duals),'distant_proof.tsv.gz')
    write(pd.concat(history,ignore_index=True),'distant_ratios.tsv.gz')
    write(pd.DataFrame(outer),'distant_outer.tsv.gz')


if __name__=='__main__':
    run()
