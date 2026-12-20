# reviews/synthesis_gene_check/code/dna.py
"""Independent integer checks and an explicit per-gene loop for each CpG stratum."""
from inputs import (np, pd, bf, AUTO, KEY, FIELD, GEN, W, OUT, CORE,
                    read, register, report_inputs, save, dna_libraries, intervals, CHECKED)

def load(chrom, key, index):
    path = W/"retained"/key/f"{chrom}.npz"
    register(path)
    tag = "grid" if key=="cg" else key.split("/")[-1].lower()
    assert CHECKED[path] == index.loc[chrom,tag]
    return np.load(path)

def grouped_signals(chrom, index, ids, juvenile):
    with load(chrom,"cg",index) as f:
        pos = f["pos"]
        old = f["rates"].min(axis=(1,2)) >= 0
        assert np.all(np.diff(pos)>0)
    out = []
    for stage, names in [("adult",ids), ("P12",juvenile)]:
        with load(chrom,"quant/"+stage,index) as f:
            assert f["fields"].tolist() == ["num_mC","num_hmC","num_modC","num_C","num_total"]
            assert f["sample_id"].tolist() == names
            data = f["raw"][:,:,:4].copy()
            assert len(data)==len(pos)
            data[:,:,3] += data[:,:,2]
            out.append(data)
    adult, early = out
    support = old & (adult[:,:,3].min(1) > 0) & (early[:,:,3].min(1)>0)
    assert support.sum()==index.loc[chrom, "dyads"]
    return pos, adult, early, support

def regional_check(pos, reads, tables, ids):
    # The original count-based tests require mean adult depth at least 10.
    good = reads[:,:,3].mean(1)>=10
    a = reads[good]
    p = pos[good]
    names = [sample+"_"+f for sample in ids for f in FIELD]
    report = {}
    for kind,t in tables.items():
        left, right = p.searchsorted(t[["start","end"]].values).T
        n = right-left
        np.testing.assert_array_equal(n,t.corrected_sites)
        actual = np.array([a[i:j].sum(axis=0) for i,j in zip(left,right,strict=True)])
        np.testing.assert_array_equal(actual.reshape(len(t),-1),t[names].values)
        np.testing.assert_array_equal(actual[:,:,3].min(1)>0,t.eligible)
        report[kind] = len(t)
    return report

def flag(pos, intervals):
    # Apply half-open union intervals to the full chromosome's ordered CG list.
    merged = bf.merge(intervals[KEY])
    result = np.zeros(len(pos),dtype=bool)
    for i,j in pos.searchsorted(merged[["start","end"]].values):
        result[i:j] = True
    return result

def pair_weights(arms, group):
    # Return independent weights over inside/rest CGs with equal mass per shared bin.
    G = 1 + int(group.max())
    counts = np.array([np.bincount(group[x], minlength=G) for x in arms])
    smaller = np.minimum(*counts)
    mass = int(smaller.sum())
    if mass<10:
        return None
    out = []
    for j,where in enumerate(arms):
        code = group[where]
        weights = smaller[code] / (mass*counts[j,code])
        assert abs(weights.sum()-1)<1e-10
        out.append((where, weights))
    return mass,out

def summarize(g, a, e, pos, masks):
    # These inputs only include sites observed in all 16 pools.
    gain, below, all_gain, active = masks
    parts = np.bincount(gain.astype(int),minlength=2)
    eligible = parts.min()>=10
    if not eligible and min(all_gain.sum(), (~all_gain).sum())<10:
        return []
    values = a[:,:,:3]*100.0/a[:,:,3,None]
    early = e[:,:,:3]*100.0/e[:,:,3,None]
    rows = []
    def output(test,fold,z,w,count,j):
        # Calculate each sample first. Index order matches the donor table.
        labels = ("M","H","T")
        scores = np.einsum("i,ijk->jk",w, values[z])
        pre = np.einsum("i,ijk->jk",w,early[z])
        entry = {"chrom":g.chrom,"gene_id":g.gene_id,"gene":g.row_id,"strand":g.strand,
                 "test":test,"fold":fold,"arm":("inside","rest")[j],"sites":count}
        for prefix,y in [("",scores), ("P",pre)]:
            for k,lab in enumerate(labels):
                entry.update({prefix+lab+str(i):v for i,v in enumerate(y[:,k])})
        # Reliability safeguard for unstable 5hmCG share when the denominator is small.
        entry["min_typed"] = int(a[z,:,:2].sum(axis=(0,2)).min())
        entry["min_reads"] = int(a[z,:,3].sum(axis=0).min())
        entry["effective_sites"] = float(1/(w@w))
        rows.append(entry)
    for key,basis,contrast in [
        ("all",gain,np.ones(len(pos),bool)), ("body",gain,np.abs(pos-g.tss)>2000),
        ("high_cov",gain,a[:,:,3].min(1)>=5), ("versus_below",gain,gain|below),
        ("all_gains",all_gain,np.ones(len(pos),bool)), ("outside_ATAC",gain,~active), ("ATAC",gain,active)]:
        where = [np.flatnonzero(basis&contrast), np.flatnonzero(~basis&contrast)]
        if min(map(len,where))<10:
            continue
        for j,z in enumerate(where):
            output(key,"all",z,np.full(len(z),1/len(z)),len(z),j)
            if key=="all":
                r = a[z].sum(axis=0)
                rate = r[:,:3]*100.0/r[:,3,None]
                for k,lab in enumerate(("M","H","T")):
                    rows[-1].update({"read_"+lab+str(i):v for i,v in enumerate(rate[:,k])})
    if not eligible:
        return rows
    arms = [np.flatnonzero(gain),np.flatnonzero(~gain)]
    for choose,test in [([0,2],"2"),([1,3],"1")]:
        def binned(q,k,width):
            # Match the original stored single-precision bins, with double-precision readout.
            v = q[:,choose,k].astype("f4").mean(1)
            return np.minimum(np.floor(v/width), (100//width)-1).astype(int)
        T = binned(values,2,5)
        H = binned(values,1,5)
        P = binned(early,2,10)
        for k,group in [("T",T),("TH",20*T+H),("THearly",200*T+10*H+P)]:
            weights = pair_weights(arms,group)
            if weights is None:
                continue
            mass,pairs = weights
            for j,(z,w) in enumerate(pairs):
                output(k,test,z,w,mass,j)
    return rows

def main():
    pools,juvenile = dna_libraries()
    ids = pools["sample"].tolist()
    index = read(GEN).set_index("chrom")
    G, U = intervals()
    A = read(CORE/"atac.tsv.gz")
    ub = read(CORE/"ub.tsv.gz")
    links = []
    rows = []
    for c in AUTO:
        p,a,e,support = grouped_signals(c,index,ids,juvenile)
        g,u = [x.loc[x.chrom.eq(c)] for x in [G,U]]
        qc = regional_check(p,a,{"genes":g,"peaks":u},ids)
        p, a, e = p[support],a[support], e[support]
        gain = flag(p,u[u.use & u.Annotation.eq("K119ub_Up")])
        below = flag(p,u[u.use & u.Annotation.eq("K119ub_Invariant")])
        # All called H2AK119ub gains including summits omitted by PI, DNA-ineligible and masked peaks.
        # Gene spans themselves must stay clean.
        all_gain = flag(p,ub[ub.chrom.eq(c) & ub.direction.eq("gain")])
        active = flag(p,A[A.chrom.eq(c)&A.clean])
        assert (gain<=all_gain).all() and not (gain&below).any()
        solo = g.loc[g.iso & g.use].sort_values("start")
        assert (solo.start.to_numpy()[1:]>=solo.end.to_numpy()[:-1]).all()
        extra = 0
        included = 0
        for example in solo.itertuples():
            lo, hi = p.searchsorted([example.start,example.end])
            extra += int((all_gain[lo:hi] & ~gain[lo:hi]).sum())
            included += int(gain[lo:hi].sum())
            rows.extend(summarize(example,a[lo:hi],e[lo:hi],p[lo:hi],
                                  [b[lo:hi] for b in [gain,below,all_gain,active]]))
        qc.update(dict(chrom=c,common_CpGs=len(p),solo_genes=len(solo),within= included,extra=extra))
        links.append(qc)
        print(qc,flush=True)
        del p,a,e,all_gain,active
    z = pd.DataFrame(rows)
    assert not z.duplicated(["gene_id","test","fold","arm"]).any()
    z.to_parquet(OUT/"direct_regions.parquet",index=False,compression="zstd")
    save(pd.DataFrame(links),"count_check.tsv")
    report_inputs("dna")
    print(z.groupby(["test","fold","arm"]).size().to_string())

if __name__=="__main__":
    main()
