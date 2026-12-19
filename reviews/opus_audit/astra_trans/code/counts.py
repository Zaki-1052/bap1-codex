# research/reviews/opus_audit/astra_trans/code/counts.py
"""Opus audit (unit astra_trans): independent streaming of the 12 lab 100 kb
Hi-C coolers to recompute trans contact preference among the Zhao et al. 2026
enhancer-dense windows. Written without reading Astra's network.py or
contact_effects.py.

For each library and each bin mask, this script stores
  R[i, b]  : trans contact total of valid autosomal bin i with valid bins on
             autosome b (raw counts and ICE-balanced counts c*w_i*w_j),
  O[a, b]  : sum over ordered bin pairs i on a, j on b (a != b) of
             C_ij * f_i * g_j, for several panel pairs (f, g = fraction of the
             bin covered by the union of the panel's windows).
Downstream (effects.py) forms expectations from R and contrasts across
libraries. Pixels are read directly from the HDF5 cooler layout
(symmetric-upper storage, multiplicative 'weight').

Usage: python counts.py <windows.tsv> <outdir> <nproc> [comma-separated library names]
"""
import os, sys, time, json, hashlib
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
from pathlib import Path
import numpy as np, pandas as pd, h5py

BASE = Path('/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation')
LIBS = {f'{age}_{g}_M{r}': BASE / f'coolers/100kb/{age}/{g}_M{r}.100kb.cool'
        for age in ['P13', 'adult'] for g in ['ctrl', 'mut'] for r in [1, 2, 3]}
EXTRA = {'adult_ctrl_M2_ds_to_M1': BASE / 'diagnostics/WT2_downsampled_to_WT1.100kb.cool',
         'adult_ctrl_M3_ds_to_M1': BASE / 'diagnostics/WT3_downsampled_to_WT1.100kb.cool'}
CRE = Path('/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed')
MERGED_BL = Path('/data2/codex/repos/mariner_hi-c/abc/reference/mm10_merged_blacklist.bed')
ENCODE_BL = Path('/data2/rs_256/hic/cool/mariner_hi-c/tads/mm10-blacklist.v2.bed')
LABDOM = Path('/data2/rs_256/hic/cool/exploratory/megaenhancer_report/results/enh_domains_mega.bed')
AUTO = [f'chr{i}' for i in range(1, 20)]
NA = len(AUTO)
BIN = 100000
CHUNK = 20_000_000
PAIRS = [('enh', 'enh'), ('enh_clean', 'enh_clean'), ('gene', 'gene'), ('gene_clean', 'gene_clean'),
         ('enh', 'gene'), ('lab', 'lab')]


def bed(p):
    return pd.read_csv(p, sep='\t', header=None, usecols=[0, 1, 2], names=['chrom', 'start', 'end'])


def load_bins(path):
    with h5py.File(path, 'r') as h:
        names = [x.decode() for x in h['chroms/name'][:]]
        assert h['bins/weight'].attrs['divisive_weights'] == False  # multiplicative ICE weights
        b = pd.DataFrame({'chrom': np.array(names)[h['bins/chrom'][:]],
                          'start': h['bins/start'][:].astype(np.int64),
                          'end': h['bins/end'][:].astype(np.int64),
                          'weight': h['bins/weight'][:]})
        attrs = {k: (v.item() if hasattr(v, 'item') else v) for k, v in h['bins/weight'].attrs.items()}
        meta = {'sum': int(h.attrs['sum']), 'nnz': int(h.attrs['nnz']), 'storage': h.attrs['storage-mode'],
                'bin_size': int(h.attrs['bin-size']), 'weight_attrs': {k: str(v) for k, v in attrs.items()}}
    assert meta['storage'] == 'symmetric-upper' and meta['bin_size'] == BIN
    return b, meta


def overlap_bins(bins, b):
    hit = np.zeros(len(bins), bool)
    for c, g in b.groupby('chrom'):
        m = np.flatnonzero((bins.chrom == c).to_numpy())
        if len(m) == 0:
            continue
        s = bins.start.to_numpy()[m]; e = bins.end.to_numpy()[m]
        gs = np.sort(g.start.to_numpy()); ge = g.end.to_numpy()[np.argsort(g.start.to_numpy())]
        # brute force is fine at 100 kb (<= 2k bins per chromosome)
        hit[m] = ((s[:, None] < ge[None, :]) & (e[:, None] > gs[None, :])).any(axis=1)
    return hit


def coverage(bins, iv):
    """Fraction of each bin covered by the union of intervals iv (half-open)."""
    cov = np.zeros(len(bins))
    for c, g in iv.groupby('chrom'):
        g = g.sort_values('start')
        # merge union
        merged = []
        for s, e in zip(g.start, g.end):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        idx = np.flatnonzero((bins.chrom == c).to_numpy())
        bs = bins.start.to_numpy()[idx]; be = bins.end.to_numpy()[idx]
        for s, e in merged:
            ov = np.clip(np.minimum(be, e) - np.maximum(bs, s), 0, None)
            cov[idx] += ov
    width = (bins.end - bins.start).to_numpy()
    return cov / width


def build_masks(bins_list, names):
    ref = bins_list[0][['chrom', 'start', 'end']]
    for b in bins_list[1:]:
        assert ref.equals(b[['chrom', 'start', 'end']]), 'bin tables differ between libraries'
    auto = ref.chrom.isin(AUTO).to_numpy()
    full = ((ref.end - ref.start) == BIN).to_numpy()
    lib_valid = {}
    for n, b in zip(names, bins_list):
        w = b.weight.to_numpy()
        ok = auto & np.isfinite(w) & (w > 0)
        med = np.median(w[ok])
        lib_valid[n] = ok & full & (w / med <= 5) & (w / med >= 0.2)
        print(n, 'autosomal finite', int(ok.sum()), 'within 5x and full', int(lib_valid[n].sum()), 'median w', med, flush=True)
    common = np.logical_and.reduce([lib_valid[n] for n in names])
    cre = overlap_bins(ref, bed(CRE))
    merged = overlap_bins(ref, bed(MERGED_BL))
    encode = overlap_bins(ref, bed(ENCODE_BL))
    masks = {'merged': common & ~merged & ~cre,
             'encode': common & ~encode & ~cre,
             'cre_only': common & ~cre}
    print('common across libraries (full, finite, 5x):', int(common.sum()))
    for k, m in masks.items():
        print('mask', k, int(m.sum()), flush=True)
    return ref, masks, lib_valid


def panels(ref, windows):
    w = windows
    lab = bed(LABDOM)
    sets = {'enh': w[w.panel.eq('enh')], 'enh_clean': w[w.panel.eq('enh') & ~w.merged_blacklist & ~w.cre],
            'gene': w[w.panel.eq('gene')], 'gene_clean': w[w.panel.eq('gene') & ~w.merged_blacklist & ~w.cre],
            'lab': lab[lab.chrom.isin(AUTO)]}
    return {k: coverage(ref, v[['chrom', 'start', 'end']]) for k, v in sets.items()}


def stream(task):
    name, path, outdir, masks, F, ref_chrom = task
    t0 = time.time()
    with h5py.File(path, 'r') as h:
        w = h['bins/weight'][:]
        nnz = h['pixels/bin1_id'].shape[0]
        names = [x.decode() for x in h['chroms/name'][:]]
        chrom_of_bin = np.array(names)[h['bins/chrom'][:]]
        assert np.array_equal(chrom_of_bin, ref_chrom)
        aidx = np.full(len(w), -1, np.int64)
        for k, c in enumerate(AUTO):
            aidx[chrom_of_bin == c] = k
        res = {}
        per_mask = {}
        for m, valid in masks.items():
            vid = np.full(len(w), -1, np.int64)
            vid[valid] = np.arange(valid.sum())
            nv = int(valid.sum())
            wv = np.where(valid, w, 0.0)
            per_mask[m] = dict(vid=vid, nv=nv, wv=wv,
                               R_raw=np.zeros(nv * NA), R_bal=np.zeros(nv * NA),
                               O_raw={p: np.zeros(NA * NA) for p in PAIRS},
                               O_bal={p: np.zeros(NA * NA) for p in PAIRS},
                               fv={k: np.where(valid, f, 0.0) for k, f in F.items()})
        npx = 0
        for s in range(0, nnz, CHUNK):
            e = min(s + CHUNK, nnz)
            b1 = h['pixels/bin1_id'][s:e]; b2 = h['pixels/bin2_id'][s:e]; cnt = h['pixels/count'][s:e].astype(np.float64)
            assert (b1 <= b2).all()
            a1 = aidx[b1]; a2 = aidx[b2]
            trans = (a1 >= 0) & (a2 >= 0) & (a1 != a2)
            b1 = b1[trans]; b2 = b2[trans]; cnt = cnt[trans]; a1 = a1[trans]; a2 = a2[trans]
            npx += int(trans.sum())
            for m, d in per_mask.items():
                v1 = d['vid'][b1]; v2 = d['vid'][b2]
                keep = (v1 >= 0) & (v2 >= 0)
                v1 = v1[keep]; v2 = v2[keep]; c = cnt[keep]; x1 = a1[keep]; x2 = a2[keep]
                cb = c * d['wv'][b1[keep]] * d['wv'][b2[keep]]
                for arr, val in ((d['R_raw'], c), (d['R_bal'], cb)):
                    arr += np.bincount(v1 * NA + x2, weights=val, minlength=arr.size)
                    arr += np.bincount(v2 * NA + x1, weights=val, minlength=arr.size)
                for (p, q) in PAIRS:
                    fp = d['fv'][p][b1[keep]]; fq2 = d['fv'][q][b2[keep]]
                    fq1 = d['fv'][q][b1[keep]]; fp2 = d['fv'][p][b2[keep]]
                    sel = ((fp > 0) | (fq1 > 0)) & ((fq2 > 0) | (fp2 > 0))
                    if not sel.any():
                        continue
                    for arr, val in ((d['O_raw'][(p, q)], c), (d['O_bal'][(p, q)], cb)):
                        vs = val[sel]
                        arr += np.bincount(x1[sel] * NA + x2[sel], weights=vs * fp[sel] * fq2[sel], minlength=NA * NA)
                        arr += np.bincount(x2[sel] * NA + x1[sel], weights=vs * fp2[sel] * fq1[sel], minlength=NA * NA)
        out = {}
        for m, d in per_mask.items():
            out[f'{m}__valid'] = masks[m]
            out[f'{m}__R_raw'] = d['R_raw'].reshape(d['nv'], NA)
            out[f'{m}__R_bal'] = d['R_bal'].reshape(d['nv'], NA)
            for (p, q) in PAIRS:
                out[f'{m}__O_raw__{p}__{q}'] = d['O_raw'][(p, q)].reshape(NA, NA)
                out[f'{m}__O_bal__{p}__{q}'] = d['O_bal'][(p, q)].reshape(NA, NA)
        np.savez_compressed(Path(outdir) / f'{name}.npz', **out)
    msg = f'{name} done trans_pixels={npx} seconds={time.time() - t0:.1f}'
    print(msg, flush=True)
    return name, npx


def main():
    windows = pd.read_csv(sys.argv[1], sep='\t')
    outdir = Path(sys.argv[2]); outdir.mkdir(parents=True, exist_ok=True)
    nproc = int(sys.argv[3])
    allp = dict(LIBS); allp.update(EXTRA)
    bl, metas = [], {}
    for n, p in allp.items():
        b, meta = load_bins(p)
        bl.append(b); metas[n] = meta | {'path': str(p), 'size': p.stat().st_size, 'mtime_ns': p.stat().st_mtime_ns}
    ref, masks, lib_valid = build_masks(bl[:12], list(LIBS))
    # extras use the 12-library common masks intersected with their own validity
    for n, b in zip(list(EXTRA), bl[12:]):
        w = b.weight.to_numpy(); auto = ref.chrom.isin(AUTO).to_numpy()
        ok = auto & np.isfinite(w) & (w > 0); med = np.median(w[ok])
        own = ok & (w / med <= 5) & (w / med >= .2)
        print(n, 'primary-mask bins lacking own valid weight', int((masks['merged'] & ~own).sum()))
    F = panels(ref, windows)
    for k, f in F.items():
        for m, v in masks.items():
            print('panel', k, 'mask', m, 'bins touched', int((f > 0).sum()), 'usable', int(((f > 0) & v).sum()),
                  'bp retained', round(float((f * v).sum() * BIN)), 'bp total', round(float(f.sum() * BIN)))
    np.savez_compressed(outdir / 'design.npz', **{f'mask__{k}': v for k, v in masks.items()},
                        **{f'panel__{k}': v for k, v in F.items()},
                        chrom=ref.chrom.to_numpy().astype('U5'), start=ref.start.to_numpy())
    (outdir / 'library_meta.json').write_text(json.dumps(metas, indent=1))
    tasks = []
    for n, p in allp.items():
        ms = masks
        if n in EXTRA:
            b = bl[list(allp).index(n)]
            w = b.weight.to_numpy(); ok = np.isfinite(w) & (w > 0)
            ms = {k: v & ok for k, v in masks.items()}
        tasks.append((n, str(p), str(outdir), ms, F, ref.chrom.to_numpy()))
    # /dev/shm is read-only in this sandbox, so multiprocessing.Pool cannot start.
    # Instead each invocation processes the comma-separated library subset in argv[4]
    # sequentially; three invocations run side by side (nproc kept for the record).
    subset = sys.argv[4].split(',') if len(sys.argv) > 4 else [t[0] for t in tasks]
    for t in tasks:
        if t[0] in subset:
            stream(t)


if __name__ == '__main__':
    main()
