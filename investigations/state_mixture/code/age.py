# investigations/state_mixture/code/age.py
"""Distinguish an age-specific ATAC marker comparison from a quantitative age ranking."""
from common import *
from weighting import derive,balance,single_collection
from effects import stat,chromosome_jackknife
from panels import read_panels,eligible
from scipy.stats import spearmanr

STEPS = {
    'P04P07pro':['P04pro','P07pro'],
    'P04P07diff':['P04diff','P07diff'],
    'P04P07mat':['P04mat','P07mat'],
    'P14diff':['P14diff'],
    'P14mat':['P14mat']
}
PRIOR = .25
BANDS = [0.,.1,.3,1.,3.,np.inf]
SEED = 375508


def tails(idx,score,number=None):
    # Ties arise in sparse numerator classes. Break them independently of genomic location.
    count = number if number is not None else int(len(idx)//5)
    assert count>=30 and len(idx)>=2*count
    order = np.lexsort((np.random.default_rng(SEED).random(len(idx)),score[idx]))
    return np.sort(idx[order[-count:]]),np.sort(idx[order[:count]])


def residual(idx,prof,selected):
    # This score defines candidate loci only. Balancing uses the original linear profiles.
    target = np.log(prof[selected].to_numpy().mean(1)+PRIOR)
    exclude = [v for v in STATES if v not in selected]
    design = np.c_[np.ones(len(prof)),np.log(prof[exclude].to_numpy()+PRIOR)]
    beta = np.linalg.lstsq(design[idx],target[idx],rcond=None)[0]
    return target-design@beta


def matched_weights(prof,tech,ctrl,selected,ii,jj):
    remain = [v for v in STATES if v not in selected]
    ids = np.r_[ii,jj]
    sub = prof.iloc[ids]
    rows = [sub[remain].to_numpy(),tech.iloc[ids].to_numpy(dtype=float),
            np.log2(sub[GC].to_numpy()+PRIOR)]
    if ctrl is not None:
        rows.extend([ctrl[ids],np.log2(ctrl[ids]+PRIOR)])
    x = np.column_stack(rows)
    return balance(x[:len(ii)],x[len(ii):],'overlap')


def smooth_meta(wa,wb):
    return dict(ess_a=1./(wa@wa),ess_b=1./(wb@wb),largest_a=wa.max(),largest_b=wb.max(),
                max_standardized_gap=np.nan)


def summarize_ref(s,ref,ii,jj,wa,wb):
    a = (wa@ref.iloc[ii].to_numpy())
    b = (wb@ref.iloc[jj].to_numpy())
    fields = {k:i for i,k in enumerate(STATES)}
    index = [fields[v] for v in STEPS[s]]
    # P4/P7 summaries are equal-weight averages of the two reference time points.
    a0,b0 = a[0],b[0]
    h,k = a[index].mean(),b[index].mean()
    assert (a>0).all() and (b>0).all()
    g = np.log2(a/b)
    rel = np.log2(h/k)-np.log2(a0/b0)
    other = [i for i in range(9) if i not in index and i!=0]
    rest = np.delete(g,index)
    res = dict(p63_a=a0,p63_b=b0,target_a=h,target_b=k,
             target_shift=rel,largest_other_gc=(g[other]-g[0]).max(),
             other_span=np.ptp(rest),other_gc_span=np.ptp(np.delete(g[:9],index)),
             p14diff_shift=g[7]-g[0],p14mat_shift=g[8]-g[0],
             top=STATES[np.argmax(g)],bottom=STATES[np.argmin(g)])
    for delta in [.02,.05,.2]:
        name = 'mix'+str(int(100*delta))
        res[name] = np.log2((1+delta*(h/a0-1))/(1+delta*(k/b0-1)))
    return res,pd.DataFrame(dict(state=STATES,a=a,b=b,ratio=g))


def membership(x,p,anchor):
    z = p[p['mode'].eq('main') & p.kind.eq('published')].set_index('name')
    def pub(key):
        return z.loc[key,'ordered_ids']
    out = dict()
    for s in STEPS:
        state = CELL_TYPES[STEPS[s][0]]
        out[s] = pub(state),pub(CELL_TYPES[GC])
    ii = np.unique(np.concatenate([u for t in out.values() for u in t]))
    assert anchor[ii].all()
    return out


def choices(x,prof,tech,controls,indices,published):
    band = np.digitize(prof[GC],BANDS[1:-1])
    for name,s in STEPS.items():
        score = (prof[s].to_numpy().mean(1)+.5)/(prof[GC].to_numpy()+.5)
        a,b = published[name]
        for region,idx in indices.items():
            def record(key,ii,jj,weights=None,old='none',test='all'):
                if weights is None:
                    wa,wb = [np.full(len(k),1./len(k)) for k in [ii,jj]]
                    support = smooth_meta(wa,wb)
                else:
                    wa,wb,support = weights
                meta = dict(step=name,subset=region,method=key,bulk_train=old,bulk_test=test,
                            overlap_pub_a=len(np.intersect1d(a,ii)),overlap_pub_b=len(np.intersect1d(b,jj)),
                            n_a=len(ii),n_b=len(jj),**support)
                return meta,ii,jj,wa,wb
            if region=='all':
                yield record('published',a,b)
            hi,lo = tails(idx,score,500)
            yield record('rank500',hi,lo)
            for j in range(5):
                members = idx[band[idx]==j]
                hi,lo = tails(members,score)
                yield record('band'+str(j),hi,lo)
            left,right = tails(idx,residual(idx,prof,s))
            for old,test in [('none','all'),('March','July'),('July','March')]:
                ctrl = None if old=='none' else controls[old]
                w = matched_weights(prof,tech,ctrl,s,left,right)
                yield record('conditional',left,right,w,old,test)


def genomic(x,ii,jj,wa,wb,y):
    # Chromosome composition check, fixing the state-marker selection and weights.
    a = x.chrom.to_numpy()[ii]
    b = x.chrom.to_numpy()[jj]
    full = np.log2((wa@y[ii])/(wb@y[jj]))
    series = []
    for c in AUTO:
        i,j = a!=c,b!=c
        ma,mb = (wa[i]@y[ii[i]])/wa[i].sum(),(wb[j]@y[jj[j]])/wb[j].sum()
        series.append(stat(np.log2(ma/mb),exact=False)['effect'])
    return chromosome_jackknife(stat(full,exact=False)['effect'],series)


def run():
    p = read_panels()
    x = positions()
    _,anchor = eligible(x,'main')
    pub = membership(x,p,anchor)
    all_ids = np.flatnonzero(anchor)
    sub_ids = np.flatnonzero(anchor&x.primary.to_numpy())
    ix = {'all':all_ids,'distal':sub_ids}
    raw = {a:bulk_counts(a) for a in ASSAYS}
    norm = {s:normal_counts(x,s) for s in ['F','M']}
    profiles,_,tech,ctrl = derive(norm,x,anchor,raw['end'])
    result,summary,signals,weights,comparisons = [],[],[],[],[]
    number = 0
    for train,test in [('F','M'),('M','F')]:
        print('train',train,'test',test,flush=True)
        per_library = {}
        for meta,ii,jj,wa,wb in choices(x,profiles[train],tech,ctrl,ix,pub):
            number+=1
            fit = 'age_'+str(number)
            assert not np.intersect1d(ii,jj).size and anchor[ii].all() and anchor[jj].all()
            assert np.isclose(wa.sum(),1) and np.isclose(wb.sum(),1)
            meta.update(fit=fit,train=train,ref=test)
            for role,view in [('training',train),('heldout',test)]:
                info,data = summarize_ref(meta['step'],profiles[view],ii,jj,wa,wb)
                meta.update({role+'_'+key:v for key,v in info.items()})
                summary.append(data.assign(fit=fit,ref=view,role=role))
            weights.append(dict(fit=fit,a=ii,b=jj,wa=wa,wb=wb))
            bulk = meta['bulk_test']
            for assay in (ASSAYS if bulk=='all' and meta['subset']=='all' else ['end']):
                u,v = wa@raw[assay][ii],wb@raw[assay][jj]
                assert (u>0).all() and (v>0).all()
                ratio = np.log2(u/v)
                if bulk=='all':
                    infer = stat(ratio)
                    if assay=='end':
                        infer.update(genomic(x,ii,jj,wa,wb,raw[assay]))
                else:
                    infer = single_collection(ratio,bulk)
                signals.append(dict(fit=fit,assay=assay,**dict(zip(NAMES,ratio))))
                result.append({**meta,'assay':assay,**infer})
                if bulk=='all' and meta['subset']=='all':
                    per_library[meta['step'],meta['method'],assay] = ratio
        for age in STEPS:
            for a,b in [('rank500','published'),('rank500','conditional'),('band4','band0'),
                        ('band3','band1')]:
                for assay in ASSAYS:
                    z = per_library[age,a,assay]-per_library[age,b,assay]
                    comparisons.append(dict(train=train,ref=test,assay=assay,numerator=age,
                                            contrast=a+' minus '+b,**stat(z)))
            if age!='P14mat':
                for method in ['rank500','conditional']:
                    z = per_library[age,method,'end']-per_library['P14mat',method,'end']
                    comparisons.append(dict(train=train,ref=test,assay='end',numerator=age,
                                            contrast=method+' minus P14mat',**stat(z)))
    tab = pd.DataFrame(result)
    write(tab,'age_markers.tsv.gz')
    write(pd.concat(summary,ignore_index=True),'age_normal_profiles.tsv.gz')
    write(pd.DataFrame(signals),'age_libraries.tsv.gz')
    write(pd.DataFrame(comparisons),'age_differences.tsv.gz')
    save(pd.DataFrame(weights),OUT/'age_weights.parquet')
    print(tab.query("subset=='all' and assay=='end' and bulk_test=='all'")[[
        'train','step','method','ess_a','ess_b','heldout_target_shift','heldout_largest_other_gc',
        'heldout_mix5','effect','lo','hi','march','july']].round(3).to_string(index=False))


if __name__=='__main__':
    run()
