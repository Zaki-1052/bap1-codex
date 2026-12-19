# investigations/state_mixture/code/match.py
"""Balance whole reference profiles before evaluating independent adult library ratios."""
from argparse import ArgumentParser
from time import monotonic
from panels import eligible,read_panels
from model import class_names,PAIR_TARGETS
from weighting import *

MAIN = [('R_gain','anchor'),('R_below','anchor'),('G_both','anchor'),('G_neither','anchor'),
        ('L_acloss','anchor'),('L_rest','anchor'),('G_all','anchor'),('L_all','anchor')]+PAIR_TARGETS[:3]
DISTAL = [('RD_gain','anchor'),('GD_both','anchor'),('LD_acloss','anchor'),
          ('RD_gain','RD_below'),('GD_both','GD_neither'),('LD_acloss','LD_rest')]
BATCHES = [('March','July'),('July','March')]


def choices(series):
    # Pooled normal matching and out-of-sample normal checks have different purposes.
    if series=='reference':
        for train,test in HOLDOUT:
            yield 'main','11',train,test,'states','reference','none','all',MAIN+DISTAL
        yield 'main','11','both','both','fine','reference','none','all',MAIN
        yield 'main','11','both','both','states','context','none','all',MAIN
    elif series=='control':
        for train,test in HOLDOUT:
            for old,new in BATCHES:
                yield 'main','11',train,test,'states','baseline',old,new,MAIN
        for old,new in BATCHES:
            yield 'main','11','both','both','states','scaled',old,new,MAIN
    elif series=='sensitivity':
        for mode,split in [('main','22'),('wide','11'),('partial','11'),('buffer','11'),('distant','11')]:
            yield mode,split,'both','both','states','reference','none','all',MAIN
    else:
        raise ValueError(series)


def sets(p,mode,split):
    q = p[(p['mode']==mode)&(p.split.eq(split)|p.kind.eq('denominator'))]
    return q.set_index('name').ordered_ids.to_dict()


def fitted(profiles,tech,controls,choiceset,ii,jj,method):
    train,states,context,old = choiceset
    ids = np.r_[ii,jj]
    r = profiles[train].iloc[ids].reset_index(drop=True)
    z = tech.iloc[ids].reset_index(drop=True)
    ctrl = controls[old][ids] if old!='none' else None
    feats = features(r,z,ctrl,states,context)
    f = feats.to_numpy(float)
    n = len(ii)
    wa,wb,support = balance(f[:n],f[n:],method)
    vals = pd.DataFrame(dict(term=feats.columns,before_a=f[:n].mean(0),before_b=f[n:].mean(0),
                             after_a=wa@f[:n],after_b=wb@f[n:]))
    return wa,wb,support,vals


def normal_diagnostic(q,ii,jj,wa,wb):
    cols = q.columns.to_list()
    va,vb = wa@q.iloc[ii].to_numpy(),wb@q.iloc[jj].to_numpy()
    result = pd.DataFrame(dict(state=cols,a=va,b=vb))
    d = {}
    for scope,classes in [('all',STATES),('granule',GRANULE),('ample',class_names('no_rare')),
                          ('fine',class_names('fine')),('adult',[GC,*OTHER])]:
        h = result.set_index('state').loc[classes]
        d['max_'+scope] = profile_limits(h.a,h.b,classes)
    h = result.set_index('state').loc[STATES]
    d['max_70'] = profile_limits(h.a,h.b,STATES,.7)
    return d,result


def verify_test(y,raw,x,ii,jj,wa,wb,scope):
    # Independent direct sum with per-site weights. A relative denominator must cancel.
    c1 = np.average(raw[ii],axis=0,weights=wa)
    c2 = np.average(raw[jj],axis=0,weights=wb)
    d = np.log2(c1)-np.log2(c2)
    keep = np.ones(12,bool) if scope=='all' else (BATCH==['March','July'].index(scope))
    effect = d[keep&BULK].mean()-d[keep&~BULK].mean()
    np.testing.assert_allclose(effect,y['effect'],atol=1.e-10)


def run(series):
    p = read_panels()
    x = positions()
    normal = {s:normal_counts(x,s,fine=True) for s in ['F','M','both']}
    raw = {key:bulk_counts(key) for key in ASSAYS}
    rows,checks,signals,library,saved_weights = [],[],[],[],[]
    current = ''
    step = 0
    tic = monotonic()
    for mode,split,train,test,states,context,old,new,tests in choices(series):
        if current!=mode:
            _,anchor = eligible(x,mode)
            profiles,rel,tech,controls = derive(normal,x,anchor,raw['end'])
            full = {a:vals/vals[anchor].mean(0) for a,vals in raw.items()}
            np.testing.assert_allclose(rel,full['end'])
            current = mode
        ids = sets(p,mode,split)
        np.testing.assert_array_equal(ids['anchor'],np.flatnonzero(anchor))
        print('Setup',mode,split,train,test,states,context,old,new,flush=True)
        for group,other in tests:
            step+=1
            ii,jj = ids[group],ids[other]
            assert not np.intersect1d(ii,jj).size
            how = 'fixed' if other=='anchor' else 'overlap'
            options = train,class_names(states),context,old
            wa,wb,support,terms = fitted(profiles,tech,controls,options,ii,jj,how)
            fit_id = series+'_'+str(step)
            meta = dict(fit_id=fit_id,mode=mode,split=split,train=train,test=test,
                        classes=states,context=context,control_train=old,bulk_test=new,
                        group=group,comparison=other,weighting=how,n_a=len(ii),n_b=len(jj))
            checks.append(terms.assign(fit_id=fit_id))
            for role,s in [('fit',train),('test',test)]:
                diagnostics,profile = normal_diagnostic(profiles[s],ii,jj,wa,wb)
                signals.append(profile.assign(fit_id=fit_id,ref=s,role=role))
                meta.update({role+'_'+key:value for key,value in diagnostics.items()})
            # Preserve exact pooled-reference and paired-comparator weights.
            if (series=='reference' and train=='both') or other!='anchor' or (
                series=='control' and train=='both' and context=='baseline'):
                for group_name,idx,wt in [('a',ii,wa),('b',jj,wb)]:
                    saved_weights.append(pd.DataFrame(dict(fit_id=fit_id,side=group_name,
                                                    id=idx.astype('i4'),weight=wt)))
            # Imbalance and support diagnostics accompany every estimate. Extremely
            # concentrated fits can yield little usable biological evidence.
            adequate = (min(support['ess_a'],support['ess_b'])>=15 and
                        max(support['largest_a'],support['largest_b'])<=.15 and
                        support['max_standardized_gap']<.03)
            assays = ASSAYS if (new=='all' and train=='both' and states=='states' and context=='reference') else ['end']
            for assay in assays:
                inference,ya,yb = compare(x,full[assay],ii,jj,wa,wb,new)
                verify_test(inference,raw[assay],x,ii,jj,wa,wb,new)
                rows.append({**meta,'assay':assay,**support,'adequate':adequate,**inference})
                for label,signal in [('a',ya),('b',yb)]:
                    library.append(dict(fit_id=fit_id,assay=assay,side=label,**dict(zip(NAMES,signal))))
                if assay=='end':
                    print(fit_id,group,other,round(support['ess_a'],1),round(support['ess_b'],1),
                          'gap',round(support['max_standardized_gap'],4),
                          'max training',np.round(meta['fit_max_all'],3),
                          'test GC',np.round(meta['test_max_granule'],3),
                          'effect',round(float(inference['effect']),3),adequate,flush=True)
        print('elapsed',round(monotonic()-tic,1),flush=True)
    write(pd.DataFrame(rows),f'match_{series}.tsv.gz')
    write(pd.concat(checks,ignore_index=True),f'match_{series}_balance.tsv.gz')
    write(pd.concat(signals,ignore_index=True),f'match_{series}_profiles.tsv.gz')
    write(pd.DataFrame(library),f'match_{series}_libraries.tsv.gz')
    save(pd.concat(saved_weights,ignore_index=True),OUT/f'match_{series}_weights.parquet')


if __name__=='__main__':
    a = ArgumentParser()
    a.add_argument('series',choices=['reference','control','sensitivity'])
    run(a.parse_args().series)
