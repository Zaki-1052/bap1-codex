# investigations/state_mixture/code/joint.py
"""Joint six-panel compatibility under richer postnatal references and crossed normal estimates."""
from feasible import *
from panels import read_panels,accessible
from dataclasses import asdict
from time import monotonic

SIX = PRIMARY[:6]


def extras():
    p = read_panels()
    x = positions()
    z,counts = reference_index()
    used = class_index().key_id
    include = z.Dev_stage.isin(['P0','P04','P07','P14'])&~z.key_id.isin(used)
    blocks = []
    for (age,label),g in z[include].groupby(['Dev_stage','Cell_type']):
        granule = label.startswith('GC_') or label.startswith('GCP_')
        if label in ['Low_quality','Apoptotic_GCs']:
            continue
        if len(g)!=2 or set(g.Sex)!={'F','M'} or g.n.sum()<10:
            continue
        if not granule and g.n.min()<10:
            continue
        key = (('earlier_' if granule else 'nongranule_')+age+'_'+label)
        block = g.assign(key=key,earlier=granule)
        blocks.append(block)
    q = pd.concat(blocks)
    assert q.key_id.is_unique and not q.key_id.isin(used).any()
    extras = {}
    for sex in ['F','M','both']:
        values = {}
        for key,block in q.groupby('key'):
            ids = block.index if sex=='both' else block[block.Sex==sex].index
            values[key] = counts[ids][:,x.order].sum(0)
        raw,prof = accessible(p,np.column_stack(list(values.values())))
        extra = pd.DataFrame(prof,columns=list(values))
        extra.index.name = 'panel_id'
        extras[sex]=extra
    write(q,'postnatal_extra_states.tsv')
    write(pd.concat([v.reset_index().assign(ref=k) for k,v in extras.items()]),'postnatal_extra_profiles.tsv.gz')
    return extras


def augment(extra,spec,kind):
    d,_ = records(spec)
    if kind in ['states','fine_bg']:
        return d,class_names(kind)
    if kind=='observed':
        # Exchange material in the empirical control template for a normal profile.
        d['input_control'] = d.base
        return d,['input_control',*STATES]
    if kind in ['earlier','postnatal']:
        z = extra[spec.reference].loc[d.panel_id]
        z.index = d.index
        names = list(z) if kind=='postnatal' else [key for key in z if key.startswith('earlier_')]
        return pd.concat([d,z],axis=1),[*class_names('fine_bg'),*names]
    if kind=='each_library':
        parts = [d]
        names = ['uniform']
        for sex in ['F','M']:
            v,s = augment(extra,replace(spec,reference=sex),'postnatal')
            use = v.loc[d.index,[k for k in s if k!='uniform']]
            use = use.add_suffix('@'+sex)
            parts.append(use)
            names.extend(list(use))
        return pd.concat(parts,axis=1),names
    raise ValueError(kind)


def assign(classes):
    core = [n.split('@')[0].split('Q')[0] for n in classes]
    earlier = np.array([tag in EARLIER or tag.startswith('earlier_') for tag in core],float)
    mature_gc = np.array([tag==GC for tag in core],float)
    return earlier,mature_gc


def make_system(d,classes,rule,origin):
    fit = System(d,classes,base='free',rule=rule)
    early,adult = assign(classes)
    c0,m0 = fit.norm,fit.norm_m
    if origin=='dominant':
        fit.const = np.stack([.7*c0-np.r_[adult,fit.z],np.r_[early,fit.z]-.02*c0])
    elif origin=='observed':
        empirical = np.array([c=='input_control' for c in classes],float)
        assert empirical.sum()==1
        fit.const = np.stack([c0-np.r_[empirical,fit.z]])
    else:
        assert origin=='free'
    return fit


def all_scenarios():
    for arm in ['F','M','both']:
        spec = Spec(train=arm,reference=HELDOUT[arm])
        for kind in ['states','fine_bg','earlier','postnatal','observed','each_library']:
            for origin in (['observed'] if kind=='observed' else ['free','dominant']):
                yield spec,kind,origin
        for other in [replace(spec,split='22'), replace(spec,mode='buffer'),
                      replace(spec,mode='wide'),replace(spec,mode='partial'),
                      replace(spec,assay='mid'),replace(spec,assay='end_dup')]:
            yield other,'states','free'


def fits():
    validate()
    extra = extras()
    rows = []
    witness = []
    conditions = []
    tic = monotonic()
    for spec,kind,origin in all_scenarios():
        desc = {**asdict(spec),'classes':kind,'origin':origin}
        d,names = augment(extra,spec,kind)
        print('dictionary',desc,len(names),'min signal',d[names].min().min(),flush=True)
        primary = spec.mode=='main' and spec.split=='11' and spec.assay=='end'
        marker = d.kind.ne('target')
        target = d.index.isin(SIX)
        cases = [('six',target),('joint',target|marker)]
        if primary:
            cases.append(('marker',marker))
        for scope,keep in cases:
            for rule in (['point','marginal','simultaneous'] if primary else ['simultaneous']):
                q = d[keep]
                model = make_system(q,names,rule,origin)
                slack,x = model.minimum()
                accurate = model.check(x,slack)
                c,m = model.unpack(x)
                e,g = assign(names)
                residuals = accurate-model.y
                lead = np.argmax(np.abs(residuals)-model.u)
                rec = dict(**desc,scope=scope,rule=rule,n_states=len(names),n_obs=len(q),
                           extra=slack,scale=m.sum(),c_early=e@c,m_early=e@m/m.sum(),
                           c_adult=g@c,m_adult=g@m/m.sum(),largest=q.index[lead],
                           active_difference=residuals[lead],allowance=model.u[lead])
                rows.append(rec)
                for j,key in enumerate(names):
                    if c[j] or m[j]:
                        witness.append(dict(**desc,scope=scope,rule=rule,state=key,
                                              ctrl=c[j],mut=m[j]/m.sum(),scale=m.sum()))
                # How much P63 granule signal can coexist with the six measured intervals?
                if primary and scope!='marker' and origin=='free' and rule!='point':
                    for pad in [0.,.05,.15]:
                        ok = slack<=pad
                        limits = {}
                        if ok:
                            a = model.coefficients(pad)
                            for label,left,right,norm in [('ctrl',g,model.z,model.norm),
                                                   ('mut',model.z,g,model.norm_m)]:
                                direction = np.r_[left,right]
                                v = lp(a,direction,norm)
                                model.check(v,pad)
                                limits[label] = direction@v
                        conditions.append(dict(**desc,scope=scope,rule=rule,slack=pad,ok=ok,**limits))
        print('time',round(monotonic()-tic,1),flush=True)
    summary = pd.DataFrame(rows)
    write(summary,'joint.tsv.gz')
    write(pd.DataFrame(witness),'joint_weights.tsv.gz')
    write(pd.DataFrame(conditions),'joint_mature_limits.tsv.gz')
    print(summary.query("mode=='main' and assay=='end' and split=='11' and rule=='simultaneous'").pivot(
            index=['train','classes','origin'],columns='scope',values='extra').round(4).to_string())


if __name__=='__main__':
    fits()
