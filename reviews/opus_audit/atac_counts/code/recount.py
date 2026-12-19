# research/reviews/opus_audit/atac_counts/code/recount.py
"""Recount adult ATAC fragments in the lab's two DiffBind peak universes and in 10 kb background bins.

Inputs (read-only):
  fragments: /data2/codex/work/retained/fragments/original/ATAC{ctrl,mut}{1..6}.parquet
             (Astra, investigations/fragments/pairs.cpp: primary proper pairs on chr1-19 from the
              251126 lab BAMs; left is 0-based, fragment = [left, left+span); duplicates kept; min MAPQ of the pair)
  fullpeak universe: ATAC_allATAC_diffbind_results_summit_appended_ap.txt (75,867 rows; ap_ml_diffbind.R, summits=TRUE)
  summit universe:   summit_diffbind/ATAC_all_annotated.xlsx (80,061 401-bp windows; the run behind S6B/C plots and 4K/4L)
Counting rule (DiffBind-like): a fragment counts for a region if it overlaps it by >=1 bp
  (summarizeOverlaps IntersectionNotEmpty on fragments). Peak coordinates are DiffBind GRanges (1-based closed),
  converted to half-open [start-1, end). MAPQ filter >= 15 (DiffBind default mapQCth), and an unfiltered variant.
Outputs: results/counts_{fullpeak,summit}_q15.tsv.gz, counts_{...}_q0.tsv.gz, bins10k_q15.tsv.gz, library_stats.tsv
"""
import datetime, json
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq

R = Path(__file__).resolve().parents[1] / 'results'
FR = Path('/data2/codex/work/retained/fragments/original')
FULL = '/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt'
SUMX = '/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx'
LIBS = [f'ATAC{g}{i}' for g in ('ctrl', 'mut') for i in range(1, 7)]
AUTO = [f'chr{i}' for i in range(1, 20)]
LEN = {}  # mm10 autosome lengths
for l in open('/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.chrom.sizes'):
    c, n = l.split()[:2]
    if c in AUTO: LEN[c] = int(n)

def log(*a):
    print(datetime.datetime.now(datetime.timezone.utc).strftime('%H:%M:%S'), *a, flush=True)

def universes():
    full = pd.read_csv(FULL, sep='\t')
    full['rid'] = np.arange(len(full))
    f = full[full.Peak_Chr.isin(AUTO)][['rid', 'Peak_Chr', 'Peak_Start', 'Peak_End', 'Fold', 'FDR', 'Conc_ctrl', 'Conc_mut']].copy()
    f.columns = ['rid', 'chr', 'start', 'end', 'Fold', 'FDR', 'Conc_ctrl', 'Conc_mut']
    s = pd.read_excel(SUMX, sheet_name='ATAC_all_annotated')
    s['rid'] = np.arange(len(s))
    s = s[s.seqnames.isin(AUTO)][['rid', 'seqnames', 'start', 'end', 'Fold', 'FDR', 'Conc_ctrl', 'Conc_mut', 'annotation']].copy()
    s.columns = ['rid', 'chr', 'start', 'end', 'Fold', 'FDR', 'Conc_ctrl', 'Conc_mut', 'annotation']
    bins = []
    for c in AUTO:
        st = np.arange(0, LEN[c], 10000)
        bins.append(pd.DataFrame(dict(chr=c, start=st + 1, end=np.minimum(st + 10000, LEN[c]))))
    b = pd.concat(bins, ignore_index=True); b['rid'] = np.arange(len(b))
    return {'fullpeak': f, 'summit': s, 'bins10k': b}

def count(frag_by_chr, reg):
    out = np.zeros(len(reg), dtype=np.int64)
    for c, idx in reg.groupby('chr').indices.items():
        if c not in frag_by_chr: continue
        starts, ends = frag_by_chr[c]
        s0 = reg['start'].values[idx] - 1; e0 = reg['end'].values[idx]
        # fragments with start < e0 and end > s0  ==  #(start<e0) - #(end<=s0)
        out[idx] = np.searchsorted(starts, e0, 'left') - np.searchsorted(ends, s0, 'right')
    return out

def main():
    U = universes()
    for k, v in U.items(): log(k, len(v), 'regions (autosomal)')
    res = {(u, q): pd.DataFrame({'rid': U[u].rid.values}) for u in U for q in (15, 0)}
    stats = []
    for lib in LIBS:
        t = pq.read_table(FR / f'{lib}.parquet').to_pandas()
        rec = dict(library=lib, proper_autosomal=len(t), q15=int((t.mapq >= 15).sum()), q30=int((t.mapq >= 30).sum()),
                   span_lt120=int((t.span < 120).sum()), span_120_250=int(((t.span >= 120) & (t.span < 250)).sum()),
                   span_ge250=int((t.span >= 250).sum()), span_median=float(t.span.median()))
        hist = np.bincount(t.span.values.astype(np.int64), minlength=1001)[:1001]
        rec['span_hist_30_60'] = json.dumps(hist[30:61].tolist())
        for q in (15, 0):
            tt = t[t.mapq >= q]
            fb = {}
            for ch, g in tt.groupby('ch'):
                c = f'chr{int(ch)}'
                st = np.sort(g.left.values.astype(np.int64)); en = np.sort(g.left.values.astype(np.int64) + g.span.values.astype(np.int64))
                fb[c] = (st, en)
            for u in U:
                res[(u, q)][lib] = count(fb, U[u])
            if q == 15:
                rec['q15_in_fullpeak'] = int(res[('fullpeak', 15)][lib].sum())
                rec['q15_in_summit'] = int(res[('summit', 15)][lib].sum())
        stats.append(rec); log(lib, rec['proper_autosomal'], rec['q15'], rec['q15_in_fullpeak'])
        del t
    for (u, q), d in res.items():
        d.to_csv(R / f'counts_{u}_q{q}.tsv.gz', sep='\t', index=False)
    for u in ('fullpeak', 'summit'):
        U[u].to_csv(R / f'universe_{u}_autosomal.tsv.gz', sep='\t', index=False)
    st = pd.DataFrame(stats); st.to_csv(R / 'library_stats.tsv', sep='\t', index=False)
    log('\n' + st.drop(columns='span_hist_30_60').to_string())

if __name__ == '__main__':
    main()
