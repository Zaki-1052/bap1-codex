# investigations/state_mixture/code/panels.py
"""Define non-ATAC targets and representative normal markers on a common CRE basis."""
from common import *
from scipy.sparse import csr_matrix
from effects import stat, chromosome_jackknife

MODES = ['main','wide','buffer','partial','distant']
SEX = ['F','M','both']
LIMITS = {'main':250,'wide':500,'buffer':250,'partial':250,'distant':250}
N_MARKERS = 500
CONTRASTS = [
    ('R_gain','R_below'),('RD_gain','RD_below'),
    ('G_both','G_neither'),('GD_both','GD_neither'), ('L_acloss','L_rest'),('LD_acloss','LD_rest'),
    ('G_all','L_all'),('G_both','L_acloss'),
    ('G_acloss','G_rest'),('L_both','L_neither')]
STATE_PAIRS = [('P14mat','P63mat'),('P14diff','P63mat'), ('P14diff','P14mat'),
               ('P07mat','P14mat'),('P07mat','P63mat'),('P07diff','P14diff'),
               ('P07pro','P63mat'),('P07pro','P07mat')]


def eligible(x,mode):
    # Variants target possible reference mismatch and marker contamination.
    assert mode in MODES
    keep = x.clear.to_numpy()
    if mode=='buffer':
        keep = (x.clean & x.visible75.eq(651)).to_numpy()
    if mode=='partial':
        keep = (x.clean & x.visible.ge(451)).to_numpy()
    far = x.nearest_target.gt(10000 if mode=='distant' else AWAY).to_numpy()
    return keep,keep&far


def source_flags(y, kind, code):
    if kind=='tiles':
        for key,base in [('G',y['gain'+code]),('L',y['loss'+code])]:
            for suffix,region in [('',True), ('D',y.distal)]:
                use = base&region
                for subset,yes in [('all',True),('both',y.flag_both), ('neither',y.flag_neither),
                                   ('acloss',y.flag_ac_loss),('rest',~y.flag_ac_loss)]:
                    yield key+suffix+'_'+subset, (use&yes).to_numpy()
    else:
        use = (y.early*10+y.late)==int(code)
        for suffix,region in [('',True),('D',y.distal)]:
            for tag in ['gain','below']:
                yield 'R'+suffix+'_'+tag, (use&region&y.group.eq('R_'+tag)).to_numpy()


def map_loci(x, y, kind, mode, code):
    clean,anchor = eligible(x,mode)
    flags = dict(source_flags(y,kind,code))
    use = np.logical_or.reduce(list(flags.values()))
    ids = pd.Series(x.index.to_numpy(),index=x.order).loc[y.cre_order].to_numpy()
    d = y.cre_distance.to_numpy()
    assert np.array_equal(np.abs(x.center.to_numpy()[ids]-y.center), d)
    close = use & (d<=LIMITS[mode])
    shared = close & clean[ids]
    v = pd.DataFrame(dict(i=np.flatnonzero(shared),cre=ids[shared],distance=d[shared],
                          center=y.center.to_numpy()[shared]))
    # Use one source per CRE, independent of its flag or effect, to preserve disjoint contrasts.
    v = v.sort_values(['cre','distance','center'])
    dup = v.duplicated('cre')
    take = np.zeros(len(y),bool)
    take[v.i[~dup]] = True
    assert not anchor[ids[take]].any()
    idx = np.flatnonzero(use)
    mapping = pd.DataFrame(dict(mode=mode,split=code,source=kind,row=idx,cre=ids[idx],distance=d[idx],
                               close=close[idx],visible=shared[idx],kept=take[idx]))
    for group,f in flags.items():
        kept = f&take
        loc = np.sort(ids[kept])
        assert np.unique(loc).size==loc.size
        support = dict(source=kind,total=int(f.sum()),any_atlas=int((f&close).sum()),
                 visible=int((f&shared).sum()),excluded_many=int((f&shared&~take).sum()),
                 number=int(kept.sum()),total_25kb=groups25(y[f]),element_25kb=groups25(x.loc[loc]),
                 near_tss=int((x.tss_distance.iloc[loc]<=2000).sum()),max_dist=LIMITS[mode])
        yield group,loc,support, mapping


def groups25(q):
    return len(q[['chrom','center']].assign(bin_id=q.center//25000).drop_duplicates(['chrom','bin_id']))


def markers(x, ref, anchor):
    """One sex defines affected and control panels. No bulk observations enter ranking."""
    ii = np.flatnonzero(anchor)
    ext = ref.iloc[ii].loc[:,STATES].to_numpy(float)
    v = ext/ext.mean(0)
    n = N_MARKERS
    def best(score,other=None,nsel=n):
        ok = np.ones(len(ii),bool) if other is None else np.asarray(other,bool)
        keep = np.flatnonzero(ok)
        assert len(keep)>=nsel
        # Avoid breaking ties by a bulk criterion. The reference rows are in genomic order.
        return np.sort(ii[keep[np.argsort(-score[keep],kind='stable')[:nsel]]])
    for k,s in enumerate(STATES):
        # Each state's comparator excludes itself. P63 granule, earlier granule, and remaining
        # classes have VISIBLE weights of .4, .2 and .4; renormalize after removing the state.
        w = np.array([.4]+[.2/len(EARLIER)]*len(EARLIER)+[.4/len(OTHER)]*len(OTHER))
        w[k]=0.
        comparator = v@(w/w.sum())
        score = v[:,k]/(.5+comparator)
        yield 'specific',s,best(score)
        # Force the second set to be disjoint from the top set and accessible in P63 granule.
        first = np.isin(ii,best(score))
        yield 'bright',s,best(score,(v[:,0]>=1)&~first)
        # An alternative to sharing the promoter-rich fraction of the distant denominator.
        yield 'distal',s,best(score,x.primary.to_numpy()[ii])
    for a,b in STATE_PAIRS:
        va,vb = v[:,STATES.index(a)],v[:,STATES.index(b)]
        score = (va+.5)/(vb+.5)
        for label,weight in [(a+'_vs_'+b,score),(b+'_vs_'+a,1/score)]:
            yield 'pair',label,best(weight)
    # Check unspecific changes in normal granule-concordant panels at distinct baseline strengths.
    cov = np.std(np.log2(v[:,:9]+.5),axis=1)
    for band,(lo,hi) in enumerate([(0,.3),(.3,1),(1,3),(3,np.inf)]):
        yield 'similar','G'+str(band),best(-cov,(v[:,0]>=lo)&(v[:,0]<hi))


def published(x,anchor):
    for s in ['P07pro','P07diff','P07mat','P14diff','P14mat','P63mat']:
        use = anchor & x.primary & x.ref_type.eq(CELL_TYPES[s])
        yield 'published', CELL_TYPES[s],np.flatnonzero(use)


def design(x,w,r):
    assignments = []
    mappings = []
    panels = []
    support = []
    refs = {sex:normal_counts(x,sex) for sex in SEX}
    def add(mode,kind,name,ids,arm='fixed',split='none'):
        ids = np.sort(ids)
        assert len(ids) and np.unique(ids).size==len(ids)
        v = x.iloc[ids]
        panels.append(dict(mode=mode,kind=kind,name=name,arm=arm,split=split,number=len(ids),
                    n_chr=v.chrom.nunique(),positions_25kb=groups25(v),
                    avg_gc=v.gc.mean()/501,avg_cg=v.cg.mean(),coding_proximal=(v.tss_distance<=2000).mean(),
                    isolated_1kb=(v.nearby_peak>1000).mean(),distal=v.primary.mean(),
                    closest_target=v.nearest_target.min(),ordered_ids=ids.astype('i4')))
    for mode in MODES:
        _,anchor = eligible(x,mode)
        print('Context',mode,'anchor',anchor.sum(),flush=True)
        add(mode,'denominator','anchor',np.flatnonzero(anchor))
        for code in SPLITS:
            for label,y in [('tiles',w),('ring',r)]:
                for name,ids,record,mapping in map_loci(x,y,label,mode,code):
                    add(mode,'target',name,ids,split=code)
                    support.append(dict(mode=mode,split=code,name=name,**record))
                mappings.append(mapping)
        for arm in SEX:
            for kind,name,ids in markers(x,refs[arm],anchor):
                add(mode,kind,name,ids,arm)
        for kind,name,ids in published(x,anchor):
            add(mode,kind,name,ids)
    panels = pd.DataFrame(panels)
    assert not panels.duplicated(['mode','kind','name','arm','split']).any()
    panels.insert(0,'panel_id',np.arange(len(panels)))
    support = pd.DataFrame(support)
    write(support,'support.tsv')
    save(pd.concat(mappings,ignore_index=True),OUT/'source_mapping.parquet')
    save(panels,OUT/'panels.parquet')
    print(support.query("mode=='main' and split=='11'").to_string(index=False))
    return panels


def sparse_selector(p):
    ids = np.concatenate(p.ordered_ids.to_list())
    lengths = p.number.to_numpy()
    a = csr_matrix((np.ones(len(ids)),ids,np.r_[0,np.cumsum(lengths)]),shape=(len(p),258052))
    np.testing.assert_array_equal(a.sum(1).A1,lengths)
    return a


def read_panels():
    p = parquet(OUT/'panels.parquet')
    np.testing.assert_array_equal(p.panel_id,p.index)
    return p


def denominators(p):
    den = p[p.kind=='denominator'].set_index('mode').panel_id
    return p['mode'].map(den).to_numpy()


def accessible(p, ref):
    """Return panel-level signal relative to the corresponding away denominator."""
    raw = sparse_selector(p)@ref
    per_site = raw/p.number.to_numpy()[:,None]
    actual = per_site/per_site[denominators(p)]
    return raw,actual


def normal(x,p):
    rows = []
    for sex in SEX:
        table = normal_counts(x,sex,fine=True)
        raw,actual = accessible(p,table.to_numpy(dtype=float))
        assert (raw>=0).all() and np.isfinite(actual).all()
        vals = pd.DataFrame(actual,columns=table.columns)
        meta = p[['panel_id','mode','kind','name','arm','split','number']].copy()
        meta['ref'] = sex
        meta['min_by_state'] = raw.min(1)
        meta['median_by_state'] = np.median(raw,axis=1)
        print(sex,'zero state-group totals',int((raw==0).sum()),flush=True)
        rows.append(pd.concat([meta,vals],axis=1))
    write(pd.concat(rows),'normal.tsv.gz')


def ratios(p):
    """Disjoint comparisons. The two age screens can largely reuse the same sites."""
    pairs = []
    def append(sub,a,b,kind,arm,code):
        x,y = [sub.loc[sub.name.eq(name)].iloc[0] for name in [a,b]]
        overlap = np.intersect1d(x.ordered_ids,y.ordered_ids)
        assert len(overlap)==0
        pairs.append(dict(mode=x['mode'],kind=kind,arm=arm,split=code,name=a+'__'+b,
                      a=x.panel_id,b=y.panel_id,n1=x.number,n2=y.number))
    for mode,z in p.groupby('mode'):
        for code in SPLITS:
            sub = z[z.split.eq(code)]
            for a,b in CONTRASTS:
                append(sub,a,b,'target','fixed',code)
        for arm in SEX:
            sub = z[z.arm.eq(arm)&z.kind.eq('pair')]
            for a,b in STATE_PAIRS:
                append(sub,a+'_vs_'+b,b+'_vs_'+a,'pair',arm,'none')
        tags = ['GC_mature_P63','GC_mature_P14','GC_diff_P14','GC_mature_P4P7','GC_diff_P4P7','GCP_postnatal']
        sub = z[z.kind.eq('published')]
        for i,j in [(0,1),(0,2),(1,3),(2,4),(3,5),(0,5)]:
            append(sub,tags[i],tags[j],'published','fixed','none')
    return pd.DataFrame(pairs)


def summarize(x,p):
    pairs = ratios(p)
    a,b = [pairs[k].to_numpy() for k in ['a','b']]
    d = denominators(p)
    comp = []
    obs = []
    vals = []
    for assay in ASSAYS:
        data = bulk_counts(assay)
        raw,norm = accessible(p,data)
        assert np.all(raw>0),(assay,raw.min(),p[(raw==0).any(axis=1)].to_string())
        y = np.log2(norm)
        # Excluding a chromosome here holds marker selection, atlas profiles and bulk libraries fixed.
        blocks = []
        for c in AUTO:
            z = data.copy()
            z[x.chrom.to_numpy()==c] = 0
            _,q = accessible(p,z)
            assert np.all(q>0)
            blocks.append(stat(np.log2(q),exact=False)['effect'])
        effect = stat(y)
        out_chr = np.stack(blocks,axis=1)
        meta = p.drop(columns=['ordered_ids']).assign(assay=assay)
        meta['min_counts'] = raw.min(1)
        meta['ctrl_relative'] = np.exp2(effect['ctrl_mean'])
        meta['mut_relative'] = np.exp2(effect['mut_mean'])
        join = [meta,pd.DataFrame(effect),pd.DataFrame(chromosome_jackknife(effect['effect'],out_chr))]
        obs.append(pd.concat(join,axis=1))
        contrast_y = y[a]-y[b]
        contrast = stat(contrast_y)
        pairs_chr = chromosome_jackknife(contrast['effect'],out_chr[a]-out_chr[b])
        comp.append(pd.concat([pairs.assign(assay=assay),pd.DataFrame(contrast),pd.DataFrame(pairs_chr)],axis=1))
        totals = pd.DataFrame(raw.astype(np.int64),columns=NAMES)
        vals.append(pd.concat([p[['panel_id','number']].assign(assay=assay,denom=d),totals],axis=1))
        np.testing.assert_allclose(effect['effect'][a]-effect['effect'][b],contrast['effect'],atol=1e-12)
    write(pd.concat(vals,ignore_index=True),'libraries.tsv.gz')
    o = pd.concat(obs,ignore_index=True)
    c = pd.concat(comp,ignore_index=True)
    write(o,'effects.tsv.gz')
    write(c,'contrasts.tsv.gz')
    print(o.query("mode=='main' and kind=='target' and assay=='end' and split=='11'")[
            ['name','number','ctrl_relative','mut_relative','effect','lo','hi','march','july','permutations']].round(3).to_string(index=False))
    print(c.query("mode=='main' and assay=='end' and arm!='both' and split!='22'")[
            ['kind','name','arm','n1','n2','effect','lo','hi','march','july','permutations']].round(3).to_string(index=False))


def main():
    x = positions()
    w,r = tables()
    p = design(x,w,r)
    normal(x,p)
    summarize(x,p)


if __name__=='__main__':
    main()
