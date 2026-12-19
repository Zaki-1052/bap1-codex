# investigations/state_mixture/code/marker_caps.py
"""Bound changes under loose empirical constraints on control marker recovery factors."""
from feasible import *
from bounds import direct_bounds,witness
from time import monotonic


def run():
    validate()
    summaries,shifts,predictions,examples = [],[],[],[]
    tic = monotonic()
    for arm in ['F','M']:
        spec = Spec(train=arm,reference=HELDOUT[arm])
        d,v = records(spec)
        markers = d[d.kind!='target']
        means = markers.base.to_numpy()
        for key in ['states','fine_bg']:
            classes = class_names(key)
            for width in [1.5,2.,3.]:
                model = System(markers,classes,rule='simultaneous')
                low = means*2.**(-width)
                high = means*2.**width
                # Every marker can have its own relative recovery in the control preparation.
                # The mutant has no explicit level constraint other than marker fold changes.
                c = np.r_[low[:,None]-model.r,model.r-high[:,None]]
                model.const = np.c_[c,np.zeros_like(c)]
                for slack in [0.,.15]:
                    meta = dict(train=arm,ref=spec.reference,classes=key,log_cap=width,slack=slack)
                    fit = model.sample(slack)
                    print(meta,fit is not None,round(monotonic()-tic,2),flush=True)
                    summaries.append(dict(**meta,admitted=fit is not None))
                    if fit is None:continue
                    model.check(fit,slack)
                    a = model.coefficients(slack)
                    for level in ['earlier','P14diff','P14mat',GC,'other']:
                        which = state_mask(classes,level)
                        row = dict(**meta,group=level)
                        for state,w,norm in [('ctrl',np.r_[which,model.z],model.norm),
                                             ('mut',np.r_[model.z,which],model.norm_m)]:
                            for label,positive in [('high',True),('low',False)]:
                                opt = lp(a,w,norm,maximize=positive)
                                model.check(opt,slack)
                                pred = model.r@opt[:len(classes)]/opt[:len(classes)].sum()
                                assert np.min(pred-low)>-1.e-6 and np.max(pred-high)<1.e-6
                                row[state+'_'+label] = w@opt
                        if level in ['earlier','P14diff','P14mat']:
                            limit,achieved,x,n = max_shift(a,which,positive=True,tolerance=.004)
                            examples.extend(witness(x,classes,meta,'shift',level,'max'))
                            row.update(shift_max=limit,attained=achieved,n_lp=n)
                        shifts.append(row)
                    bounds = direct_bounds(d,v,classes,model,slack,meta,examples,PAIR_TARGETS[:3],.01)
                    predictions.extend(bounds)
    write(pd.DataFrame(summaries),'level_compatibility.tsv')
    q = pd.DataFrame(shifts)
    tab = pd.DataFrame(predictions)
    write(q,'level_weights.tsv')
    write(tab,'level_predictions.tsv')
    write(pd.DataFrame(examples),'level_examples.tsv.gz')
    print(q.query("log_cap==2 and slack==0").round(3).to_string(index=False))
    print(tab.query("log_cap==2 and slack==0").round(3).to_string(index=False))


if __name__=='__main__':
    run()
