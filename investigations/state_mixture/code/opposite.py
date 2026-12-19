# investigations/state_mixture/code/opposite.py
"""Does replacing P63 granule signal with any younger mixture predict the observed direction?"""
from common import *
from model import STATES,HELDOUT,Spec,records,class_names
from panels import read_panels,eligible,source_flags
from effects import stat,chromosome_jackknife
from feasible import bound_pair,System
from cell_recheck import fetch
from itertools import product

REGULAR = ['main','wide','buffer','partial']


def groups(p,mode,split,distal=False):
    selected=p[(p['mode']==mode)&p.split.eq(split)].set_index('name')
    letter='D' if distal else ''
    x={}
    for state in ['G','L']:
        a=selected.loc[state+letter+'_both','ordered_ids']
        b=selected.loc[state+letter+'_acloss','ordered_ids']
        x[state+'B']=a
        x[state+'A']=b
    for k in ['GB','GA']:
        for h in ['LB','LA']:
            assert not len(np.intersect1d(x[k],x[h]))
    return x


def separate(d):
    return {k:np.setdiff1d(ids,d[k[0]+('B' if k[1]=='A' else 'A')]) for k,ids in d.items()}


def immediate_effect(x,raw,a,b):
    p,q=raw[a].mean(0),raw[b].mean(0)
    y=np.log2(p/q)
    fit=stat(y)
    omitted=[]
    for c in AUTO:
        keep=x.chrom.ne(c).to_numpy()
        first=raw[a[keep[a]]].mean(0)
        second=raw[b[keep[b]]].mean(0)
        omitted.append(stat(np.log2(first/second),exact=False)['effect'])
    return dict(n_a=len(a),n_b=len(b),**fit,**chromosome_jackknife(fit['effect'],omitted)),y


def age_predictions(pa,pb,keys):
    a,b=dict(zip(keys,pa)),dict(zip(keys,pb))
    # Predictions in units of the common reference denominator.
    for donor in keys:
        r=a[donor]/a[GC]
        s=b[donor]/b[GC]
        assert r>=0 and s>=0
        valid = bool(r>0 and s>0)
        # Preserve a measured zero for sparse reference subgroups without treating
        # that state as biologically inactive or taking a log of its zero total.
        yield dict(state=donor,a=a[donor],b=b[donor],a_vs_adult=r,b_vs_adult=s,
                positive_totals=valid,complete=np.log2(r/s) if valid else np.nan,
                ten_percent=np.log2((.9+.1*r)/(.9+.1*s)) if valid else np.nan,
                opposed=bool(r<1 and s>1) if valid else None)


def shape(ext,keys):
    out = pd.DataFrame(ext)
    younger = out[out.state.isin(EARLIER)]
    assert len(younger)==8 and younger.positive_totals.all()
    full = out[out.state.isin(STATES)]
    # With a missing sparse-class value, object-dtype summation can combine numpy
    # booleans as OR. Count true events explicitly and verify the inequalities.
    n_opposed = np.count_nonzero(younger.opposed.to_numpy(dtype=bool))
    assert n_opposed==np.count_nonzero((younger.a_vs_adult<1)&(younger.b_vs_adult>1))
    return dict(early_max_a=younger.a_vs_adult.max(),early_min_b=younger.b_vs_adult.min(),
                early_max=younger.complete.max(),early_min=younger.complete.min(),
                single_max=full.complete.max(skipna=False),n_earlier_opposed=int(n_opposed),
                n_all=len(out),broad_max=out.complete.max(skipna=False))


def max_if_dominant(pa,pb,names,mature,earlier):
    # Vertices of the permitted control simplex. At most three distinct classes are active.
    g = names.index(GC)
    i = [names.index(s) for s in EARLIER]
    k = [names.index(s) for s in [GC,*OTHER]]
    valid = []
    for young in [0.,earlier]:
        assert 0<=young<=1.-mature
        for y,j in product(i,k):
            ca=mature*pa[g]+young*pa[y]+(1.-mature-young)*pa[j]
            cb=mature*pb[g]+young*pb[y]+(1.-mature-young)*pb[j]
            valid.append(ca/cb)
    return np.log2(np.max(pa/pb)/min(valid))


def study():
    x = positions()
    p = read_panels()
    n=readtab(OUT/'normal.tsv.gz',dtype={'split':str})
    raw={key:bulk_counts(key) for key in ASSAYS}
    extra=readtab(OUT/'postnatal_extra_profiles.tsv.gz')
    full,lib,profiles,summary,omission=[],[],[],[],[]
    cell=fetch(x,eligible(x,'main')[1])
    donors={s:normal_counts(x,s,True) for s in HELDOUT}
    for mode,code,distal in product(REGULAR,SPLITS,[False,True]):
        meta=dict(mode=mode,split=code,distal=distal)
        u=groups(p,mode,code,distal)
        _,anchor=eligible(x,mode)
        for disjoint,d in [(False,u),(True,separate(u))]:
            desc=dict(**meta,disjoint=disjoint)
            i,j=d['LB'],d['GA']
            for assay,y in raw.items():
                v,z=immediate_effect(x,y,i,j)
                full.append(dict(**desc,assay=assay,**v))
                lib.append(dict(**desc,assay=assay,**dict(zip(NAMES,z))))
            for sex in HELDOUT:
                ref=donors[sex]
                keys=list(ref)
                # Divide means on the CREs by the common mean across the distant denominator.
                mean=ref.to_numpy()[anchor].mean(0)
                pa=ref.to_numpy()[i].mean(0)/mean
                pb=ref.to_numpy()[j].mean(0)/mean
                source=dict(**desc,ref=sex,n_a=len(i),n_b=len(j))
                rows=list(age_predictions(pa,pb,keys))
                profiles.extend([{**source,**a} for a in rows])
                k=keys.index(GC)
                values=shape(rows,keys)
                # Disjoint and full groups are compared with the same normal template.
                for m in [.5,.7]:
                    values['max_floor'+str(int(m*100))]=max_if_dominant(
                           pa[:len(STATES)],pb[:len(STATES)],STATES,m,.02) if min(pa.min(),pb.min())>0 else np.nan
                summary.append({**source,**values})
                if mode=='main' and code=='11' and not distal and not disjoint:
                    # Test whether one chromosome accounts for the direction in either reference.
                    for c in AUTO:
                        keep=x.chrom.ne(c).to_numpy()
                        m1=ref.to_numpy()[anchor&keep].mean(0)
                        high=ref.to_numpy()[i[keep[i]]].mean(0)/m1
                        low=ref.to_numpy()[j[keep[j]]].mean(0)/m1
                        check=list(age_predictions(high,low,keys))
                        omission.append({**source,'omit':c,**shape(check,keys)})
                    if sex!='both':
                        alt=cell[sex]
                        rows2=list(age_predictions(alt.iloc[i].mean().to_numpy(),alt.iloc[j].mean().to_numpy(),list(alt)))
                        profiles.extend([{**source,**a,'ref':'equal_'+sex} for a in rows2])
                if not disjoint:
                    xid='LD_both' if distal else 'L_both'
                    yid='GD_acloss' if distal else 'G_acloss'
                    z=n[(n['mode']==mode)&(n.split==code)&(n.ref==sex)].set_index('name')
                    one,two=z.loc[xid],z.loc[yid]
                    np.testing.assert_allclose(one[keys].to_numpy(float),pa,atol=2.e-9)
                    np.testing.assert_allclose(two[keys].to_numpy(float),pb,atol=2.e-9)
                    ext=extra[extra.ref==sex].set_index('panel_id')
                    other=[s for s in ext if s.startswith('earlier_')]
                    aa=ext.loc[one.panel_id,other].to_numpy()
                    bb=ext.loc[two.panel_id,other].to_numpy()
                    nonzero=(aa>0)&(bb>0)
                    addons=list(age_predictions(np.r_[pa[k],aa],np.r_[pb[k],bb],
                           [GC,*other]))
                    profiles.extend([{**source,**v} for v in addons[1:]])
                    if not nonzero.all():
                        print('Sparse extra profiles with zero aggregate signal',source,np.array(other)[~nonzero])
    table=pd.DataFrame(full)
    write(table,'opposite.tsv')
    write(pd.DataFrame(lib),'opposite_libraries.tsv')
    write(pd.DataFrame(profiles),'opposite_profiles.tsv.gz')
    write(pd.DataFrame(summary),'opposite_reference.tsv')
    write(pd.DataFrame(omission),'opposite_chromosomes.tsv')
    print(table.query("mode=='main' and assay=='end'")[[
            'split','distal','disjoint','n_a','n_b','effect','lo','hi','march','july','chr_lo','chr_hi'
          ]].round(3).to_string(index=False))
    print(pd.DataFrame(summary).query("mode=='main' and split=='11'").round(3).to_string(index=False))


def source():
    w,_=tables()
    rows=[]
    for split in SPLITS:
        take=dict(source_flags(w,'tiles',split))
        for dist in ['','D']:
            for separated in [False,True]:
                a=take['L'+dist+'_both']
                b=take['G'+dist+'_acloss']
                if separated:
                    a=a&~w.flag_ac_loss.to_numpy()
                    b=b&~w.flag_both.to_numpy()
                for region in ['tiles','tiles_kb']:
                    for assay in ['end','mid']:
                        y=bulk_counts(assay,region)
                        result,_=immediate_effect(w,y,np.flatnonzero(a),np.flatnonzero(b))
                        rows.append(dict(split=split,distal=dist=='D',disjoint=separated,
                                     region=region,assay=assay,**result))
    write(pd.DataFrame(rows),'opposite_source.tsv')


def prediction():
    out=[]
    for arm,who in [('F','M'),('M','F')]:
        for atoms in ['states','fine_bg']:
            spec=Spec(train=arm,reference=who,classes=atoms)
            d,_=records(spec)
            classes=class_names(atoms)
            for baseline in ['free','dominant']:
                model=System(d[d.kind.ne('target')],classes,base=baseline,rule='simultaneous')
                for error in [0.,.15]:
                    assert model.sample(error) is not None
                    a=model.coefficients(error)
                    p,q=d.loc[['L_both','G_acloss'],classes].to_numpy(float)
                    bound,value,x,n=bound_pair(a,p,q,tolerance=.005)
                    model.check(x,error)
                    measured=d.loc['L_both','effect']-d.loc['G_acloss','effect']
                    out.append(dict(train=arm,reference=who,classes=atoms,origin=baseline,slack=error,
                              measured=measured,upper=bound,attained=value,n_lp=n))
    tab=pd.DataFrame(out)
    write(tab,'opposite_bounds.tsv')
    print(tab.round(4).to_string(index=False))


if __name__=='__main__':
    study()
    source()
    prediction()
