# investigations/state_mixture/code/diagnose.py
"""Check reference domain shift and the compatibility of candidate marker sets."""
from feasible import *
from dataclasses import asdict


def state_totals(weights,names):
    w = weights/weights.sum()
    return {key:float(state_mask(names,key)@w) for key in [
        'P63mat','P14mat','P14diff','earlier','early','other','uniform']}


def scenario():
    for spec in [Spec(),Spec(train='M',reference='F'), Spec(train='both',reference='both')]:
        for label in ['states','fine_bg','states_bg','mature','granule','no_rare']:
            yield replace(spec,classes=label)
        for label in ['specific','bright','distal','pair','no_similar','published']:
            yield replace(spec,markers=label)
        for mode in ['buffer','wide','partial','distant']:
            yield replace(spec,mode=mode)
        for assay in ['end_dup','end_short','end_long','end_raw','mid']:
            yield replace(spec,assay=assay)


def run():
    validate()
    level, curves, weights, predicted, observed = [],[],[],[],[]
    for spec in scenario():
        meta = asdict(spec)
        classes = class_names(spec.classes)
        d,v = records(spec)
        marker = d[d.kind!='target']
        assert (marker[classes].to_numpy()>=0).all()
        ext = marker[classes].to_numpy()
        cols = ['panel_id','kind','name','number','base','case','effect','se','march','july']
        if spec.classes=='states' and spec.markers=='all':
            observed.append(d[cols].assign(**meta))
        for group in ['base','case']:
            for free in [False,True]:
                err,est,residuals = background(marker,classes,group,free)
                vals = dict(**meta,group=group,free_scale=free)
                freq = state_totals(est,classes)
                worst = marker.index[np.argmax(np.abs(residuals))]
                out = dict(error=err,scale=est.sum(),log_rmse=np.sqrt(np.mean(residuals**2)),
                           n=len(marker),worst=worst,**freq)
                level.append(dict(**vals,**out))
                weights.extend([{**vals,'state':state,'weight':w/est.sum()} for state,w in zip(classes,est)])
                predicted.append(d[cols].assign(**vals,is_marker=~d.kind.eq('target'),
                                  predicted=d[classes].to_numpy()@est,actual=d[group]))
        for rule in ['point','marginal','simultaneous']:
            for base,fixed in [('free',False),('dominant',False),('adult',False),('free',True)]:
                model = System(marker,classes,base,fixed,rule)
                gap,x = model.minimum()
                c,m = model.unpack(x)
                new = state_totals(m,classes)
                old = state_totals(c,classes)
                props = {f'{key}_shift':new[key]-old[key] for key in old}
                curves.append(dict(**meta,rule=rule,origin=base,fixed=fixed,n=len(marker),slack=gap,
                                   scale=m.sum(),**props))
        print('tested',meta,'rows',len(curves),flush=True)
    a = pd.DataFrame(level)
    b = pd.DataFrame(curves)
    write(a,'absolute.tsv')
    write(pd.DataFrame(weights),'absolute_weights.tsv.gz')
    write(pd.concat(predicted,ignore_index=True),'absolute_profiles.tsv.gz')
    write(pd.concat(observed,ignore_index=True),'arithmetic.tsv.gz')
    write(b,'marker_feasibility.tsv')
    print(a.query("mode=='main' and assay=='end' and group=='base' and train=='F'")[
          ['classes','markers','free_scale','error','log_rmse','worst','P63mat','earlier','other','uniform']].round(3).to_string(index=False))
    print(b.query("mode=='main' and train=='F' and origin in ['free','dominant'] and not fixed and "
                  "classes in ['states','fine_bg'] and markers=='all'").pivot_table(
        index=['classes','assay','origin'], columns='rule',values='slack').round(4).to_string())


if __name__=='__main__':
    run()
