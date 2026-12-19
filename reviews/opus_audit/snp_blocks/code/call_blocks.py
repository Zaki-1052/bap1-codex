# research/reviews/opus_audit/snp_blocks/code/call_blocks.py
"""Window genotype likelihoods and block calls per library from count_alleles.py outputs.

Site filters (all libraries alike): drop sites that are N in the lab's hard-masked reference (repeats;
lab BAMs cannot align there and paralog mismapping is likely), drop sites alt in both C57BL/6NJ and
C57BL/10J (probable B6J reference errors), cap per-site depth at CAP reads (alt and total scaled).

Per window (WIN bp) and library, counts are aggregated by strain-bitmask pattern. Hypotheses:
  B6 (alt allele probability eps at every site), het_s, hom_s for each strain s, and het_s/t (two
  different non-B6 haplotypes). For a site with strain indicator x, p_alt = eps + (1-2eps)*dose, where
  dose = 0.5*x_s (het), x_s (hom) or 0.5*(x_s+x_t). eps is the library's alt rate at sites in windows called
  B6 in a first pass (floor 1e-4).
Segmentation: per chromosome Viterbi over three dosage classes (B6, het, hom) scored by a donor-agnostic
model on sites shared by >= 6 of the 11 classical panel strains (see dose_ll), with a constant switch
penalty (PEN nats). The donor label of a window is the best strain hypothesis within its dosage class;
a block (run of one class) lists its donors with their read shares.
Outputs per library: window table (best hypothesis, its LL gain over B6, alt fraction at the best strain's
sites, reads at informative sites) and block table (runs of a non-B6 state).
Usage: python call_blocks.py <sites.npz> <libraries.tsv> <counts_dir> <out_dir>
"""
import sys, time
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

WIN = 1_000_000
CAP = 10.0
PEN = 40.0
# C57BL/6 substrains are not modelled as block donors: their private sites are sparse (B6NJ 2.7k, B10J 101k)
# and a genome-wide B6N admixture would smear long low-evidence states over every chromosome. They are
# analysed separately with pooled sites (b6n_check.py). Sites alt only in excluded strains are dropped here.
EXCLUDE = ["C57BL_6NJ", "C57BL_10J"]


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


def load_sites(path):
    S = np.load(path)
    strains = list(S["strains"])
    exbits = 0
    for e in EXCLUDE:
        exbits |= 1 << strains.index(e)
    keep = ~S["labN"] & ~S["refsus"] & ((S["mask"] & ~np.uint16(exbits)) > 0)
    return S, keep, exbits


def window_pattern_table(S, keep, cnt):
    """Aggregate capped counts by (chrom, window, pattern) for one library."""
    idx = cnt["idx"]
    ok = keep[idx]
    idx = idx[ok]
    a = cnt["alt"][ok].astype(float)
    r = cnt["ref"][ok].astype(float)
    n = a + r
    m = n > 0
    idx, a, n = idx[m], a[m], n[m]
    scale = np.minimum(1.0, CAP / n)
    a *= scale
    n *= scale
    df = pd.DataFrame({"ci": S["ci"][idx], "w": S["pos0"][idx] // WIN, "pat": S["mask"][idx] & ~np.uint16(EXBITS), "a": a, "n": n})
    return df.groupby(["ci", "w", "pat"], sort=True)[["a", "n"]].sum().reset_index()


def hypotheses(nst, use):
    H = [("B6", None, None)]
    H += [("het", s, None) for s in use]
    H += [("hom", s, None) for s in use]
    H += [("het2", s, t) for s, t in combinations(use, 2)]
    return H


def dose_matrix(pats, H, nst):
    """dose[p, h] for each pattern p and hypothesis h."""
    X = ((pats[:, None] >> np.arange(nst)[None, :]) & 1).astype(float)
    D = np.zeros((len(pats), len(H)))
    for j, (k, s, t) in enumerate(H):
        if k == "het":
            D[:, j] = 0.5 * X[:, s]
        elif k == "hom":
            D[:, j] = X[:, s]
        elif k == "het2":
            D[:, j] = 0.5 * (X[:, s] + X[:, t])
    return D


def window_ll(T, H, nst, eps):
    pats = T.pat.to_numpy().astype(np.int64)
    D = dose_matrix(pats, H, nst)
    p = eps + (1 - 2 * eps) * D
    a = T.a.to_numpy()[:, None]
    n = T.n.to_numpy()[:, None]
    ll = a * np.log(p) + (n - a) * np.log1p(-p)
    W = T[["ci", "w"]].copy()
    key = W.ci.to_numpy().astype(np.int64) * 10_000 + W.w.to_numpy()
    uk, inv = np.unique(key, return_inverse=True)
    out = np.zeros((len(uk), len(H)))
    np.add.at(out, inv, ll)
    return uk // 10_000, uk % 10_000, out


def dose_ll(T, use, eps, kmin=6):
    """Donor-agnostic dosage likelihood per window. At a site where k of the n classical panel strains carry
    ALT, a random classical haplotype carries ALT with probability q = k/n, so p_alt = eps + (1-2eps)*(d/2)*q
    for dosage d in {0,1,2}. Only sites with k >= kmin contribute (shared non-B6 alleles carry the signal)."""
    pats = T.pat.to_numpy().astype(np.int64)
    k = np.zeros(len(pats))
    for s_ in use:
        k += (pats >> s_) & 1
    q = k / len(use)
    ok = k >= kmin
    a = T.a.to_numpy()[ok, None]
    n = T.n.to_numpy()[ok, None]
    p = eps + (1 - 2 * eps) * (np.array([0.0, 1.0, 2.0])[None, :] / 2) * q[ok, None]
    ll = a * np.log(p) + (n - a) * np.log1p(-p)
    key = T.ci.to_numpy()[ok].astype(np.int64) * 10_000 + T.w.to_numpy()[ok]
    uk, inv = np.unique(key, return_inverse=True)
    out = np.zeros((len(uk), 3))
    np.add.at(out, inv, ll)
    nreads = np.zeros(len(uk))
    np.add.at(nreads, inv, n[:, 0])
    alts = np.zeros(len(uk))
    np.add.at(alts, inv, a[:, 0])
    return uk, out, nreads, alts


def viterbi(LL, pen):
    n, h = LL.shape
    score = LL[0].copy()
    back = np.zeros((n, h), np.int32)
    for i in range(1, n):
        best_prev = score.argmax()
        stay = score
        sw = score[best_prev] - pen
        use_sw = sw > stay
        back[i] = np.where(use_sw, best_prev, np.arange(h))
        score = np.where(use_sw, sw, stay) + LL[i]
    path = np.zeros(n, np.int32)
    path[-1] = score.argmax()
    for i in range(n - 1, 0, -1):
        path[i - 1] = back[i, path[i]]
    return path


def main(sites, libs, cdir, odir):
    odir = Path(odir)
    odir.mkdir(parents=True, exist_ok=True)
    global EXBITS
    S, keep, EXBITS = load_sites(sites)
    strains = list(S["strains"])
    nst = len(strains)
    chroms = list(S["chrom"])
    use = [k for k, s_ in enumerate(strains) if s_ not in EXCLUDE]
    H = hypotheses(nst, use)
    hname = [k if k == "B6" else (f"{k}:{strains[s]}" if t is None else f"het:{strains[s]}/{strains[t]}") for k, s, t in H]
    L = pd.read_csv(libs, sep="\t")
    allwin, allblk = [], []
    for lib in L.lib:
        f = Path(cdir) / f"{lib}.npz"
        if not f.exists():
            log("missing counts, skipped:", lib)
            continue
        T = window_pattern_table(S, keep, np.load(f))
        # pass 1 with eps=0.002, then re-estimate eps from B6-called windows
        eps = 0.002
        for it in range(2):
            ci, w, LLm = window_ll(T, H, nst, eps)
            best = LLm.argmax(1)
            gain = LLm.max(1) - LLm[:, 0]
            b6win = set(zip(ci[gain < 5], w[gain < 5]))
            Tm = T[[(c, x) in b6win for c, x in zip(T.ci, T.w)]]
            eps = max(1e-4, Tm.a.sum() / max(Tm.n.sum(), 1.0))
        # dosage from the donor-agnostic model (shared non-B6 alleles); donor label = best strain
        # hypothesis within the called dosage class (het: het_s or het_s/t; hom: hom_s)
        kind = np.array([k for k, _, _ in H])
        cls = {0: np.flatnonzero(kind == "B6"), 1: np.flatnonzero((kind == "het") | (kind == "het2")),
               2: np.flatnonzero(kind == "hom")}
        donor_in = {d: cls[d][LLm[:, cls[d]].argmax(1)] for d in (1, 2)}
        uk, LLdk, shared_n, shared_a = dose_ll(T, use, eps)
        pos_ = {kk: ii for ii, kk in enumerate(uk)}
        LLd = np.zeros((len(ci), 3))
        sh_n = np.zeros(len(ci))
        sh_a = np.zeros(len(ci))
        for i in range(len(ci)):
            jj = pos_.get(int(ci[i]) * 10_000 + int(w[i]))
            if jj is not None:
                LLd[i] = LLdk[jj]
                sh_n[i] = shared_n[jj]
                sh_a[i] = shared_a[jj]
        rows = []
        for c in np.unique(ci):
            sel = np.flatnonzero(ci == c)
            path = viterbi(LLd[sel], PEN)
            for j, i in enumerate(sel):
                d = int(path[j])
                donor = "" if d == 0 else hname[donor_in[d][i]].split(":")[1]
                rows.append((lib, chroms[c], int(w[i]), ["B6", "het", "hom"][d], d, donor, hname[best[i]], float(gain[i]),
                             float(LLd[i, d] - LLd[i, 0]), float(LLd[i, 1] - LLd[i, 0]), float(LLd[i, 2] - LLd[i, 1])))
        Wt = pd.DataFrame(rows, columns=["lib", "chrom", "mb", "state", "dose", "donor", "window_best", "window_gain_vs_B6",
                                         "state_gain_vs_B6", "het_vs_B6", "hom_vs_het"])
        # alt fraction and depth at the sites of the window's donor strain(s); off-donor alt rate
        Tw = T.assign(chrom=[chroms[c] for c in T.ci], mb=T.w)
        afs, ns, ntot, atot, offa, offn = [], [], [], [], [], []
        g = {k: v for k, v in Tw.groupby(["chrom", "mb"])}
        for r in Wt.itertuples():
            t = g[(r.chrom, r.mb)]
            ntot.append(t.n.sum())
            atot.append(t.a.sum())
            if r.dose == 0:
                afs.append(np.nan); ns.append(np.nan); offa.append(np.nan); offn.append(np.nan)
                continue
            bits = 0
            for s_ in r.donor.split("/"):
                bits |= 1 << strains.index(s_)
            sel = (t.pat.to_numpy() & bits) > 0
            ns.append(t.n.to_numpy()[sel].sum())
            afs.append(t.a.to_numpy()[sel].sum() / max(t.n.to_numpy()[sel].sum(), 1e-9))
            offa.append(t.a.to_numpy()[~sel].sum())  # alt reads where the donor is REF but another strain is ALT
            offn.append(t.n.to_numpy()[~sel].sum())
        Wt["alt_frac_donor_sites"] = afs
        Wt["reads_donor_sites"] = ns
        Wt["reads_all_sites"] = ntot
        Wt["alt_all_sites"] = atot
        Wt["offdonor_alt"] = offa
        Wt["offdonor_reads"] = offn
        Wt["eps"] = eps
        Wt["shared_site_reads"] = sh_n
        Wt["shared_site_alt_frac"] = sh_a / np.maximum(sh_n, 1e-9)
        allwin.append(Wt)
        # blocks = runs of the same non-B6 dosage state
        Wt = Wt.sort_values(["chrom", "mb"])
        for c, d in Wt.groupby("chrom", sort=False):
            st = d.state.to_numpy()
            mb = d.mb.to_numpy()
            i = 0
            while i < len(st):
                j = i
                while j + 1 < len(st) and st[j + 1] == st[i]:
                    j += 1
                if st[i] != "B6":
                    dd = d.iloc[i:j + 1]
                    dw = dd.groupby("donor").reads_donor_sites.sum().sort_values(ascending=False)
                    allblk.append(dict(lib=lib, chrom=c, start_mb=int(mb[i]), end_mb=int(mb[j]) + 1, n_windows=j - i + 1,
                                       state=st[i], gain_vs_B6=float(dd.state_gain_vs_B6.sum()),
                                       shared_site_alt_frac=float(dd.shared_site_alt_frac.mul(dd.shared_site_reads).sum() / max(dd.shared_site_reads.sum(), 1e-9)),
                                       shared_site_reads=float(dd.shared_site_reads.sum()),
                                       main_donor=dw.index[0], main_donor_read_share=float(dw.iloc[0] / max(dw.sum(), 1e-9)),
                                       donors=";".join(f"{k}:{v / max(dw.sum(), 1e-9):.2f}" for k, v in dw.head(4).items()),
                                       alt_frac=float((dd.alt_frac_donor_sites * dd.reads_donor_sites).sum() / max(dd.reads_donor_sites.sum(), 1e-9)),
                                       reads_donor_sites=float(dd.reads_donor_sites.sum()),
                                       offdonor_alt_frac=float(dd.offdonor_alt.sum() / max(dd.offdonor_reads.sum(), 1e-9)),
                                       offdonor_reads=float(dd.offdonor_reads.sum())))
                i = j + 1
        nb = sum(1 for b in allblk if b["lib"] == lib)
        log(lib, "eps", round(eps, 5), "windows", len(Wt), "non-B6 blocks", nb)
    W = pd.concat(allwin)
    W.to_csv(odir / "windows.tsv.gz", sep="\t", index=False, float_format="%.4g")
    B = pd.DataFrame(allblk)
    B.to_csv(odir / "blocks.tsv", sep="\t", index=False, float_format="%.4g")
    log("wrote", odir)


if __name__ == "__main__":
    main(*sys.argv[1:])
