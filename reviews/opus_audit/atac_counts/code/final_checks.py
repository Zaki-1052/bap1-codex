# research/reviews/opus_audit/atac_counts/code/final_checks.py
"""Closing checks cited in the README (each prints its own evidence):
 A. Summit run (80,061 windows): are window midpoints inside DiffBind-style union-extent consensus regions
    (peaks from >=2 of 12 files merged to their union), one window per region?
 B. Minimum MACS2 pileup among called peaks (all-fragment peaks.xls, six 250310 libraries).
 C. FastQC Nextera adapter content before and after trimming (ctrl1 R1, archived lab reports).
 D. Fragment-length counts at 36-48 bp per library (cliff at 42 bp?), from results/library_stats.tsv.
 E. Calls in the background-outlier windows chr14:2-4, 6-8, 2-8 Mb and chr7:32-34 Mb.
 F. Calibration offsets: log2(arithmetic/geometric mean library size) against my-minus-lab concentration offsets.
"""
import io, json, subprocess, zipfile
from pathlib import Path
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[1] / 'results'
SCR = Path('/data2/codex/work/scratch/opus_audit/atac_counts/provenance')
BT = '/data2/codex/work/environments/mariner_env/bin/bedtools'
FULL = '/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt'
def sh(c): return subprocess.run(c, shell=True, check=True, capture_output=True, text=True).stdout

# A
sx = pd.read_excel('/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx', sheet_name='ATAC_all_annotated')
mid = sx[['seqnames']].copy(); mid['s'] = (sx.start + 200).astype(int); mid['e'] = mid.s + 1
mp = SCR / 'summit_midpoints.bed'; mid.sort_values(['seqnames', 's']).to_csv(mp, sep='\t', header=False, index=False)
u2 = SCR / 'diffbind_like_minOverlap2.bed'; u2s = SCR / 'diffbind_like_minOverlap2.sorted.bed'
sh(f"sort -k1,1 -k2,2n {u2} > {u2s}")
inside = int(sh(f"{BT} intersect -u -a {mp} -b {u2s} | wc -l"))
per = pd.read_csv(io.StringIO(sh(f"{BT} intersect -c -a {u2s} -b {mp}")), sep='\t', header=None)
print(f'A. summit-run midpoints inside union-extent >=2-file regions: {inside} / {len(sx)}; union regions: {len(per)}; '
      f'with 0 windows {int((per[3]==0).sum())}, 1 window {int((per[3]==1).sum())}, >1 windows {int((per[3]>1).sum())}')
# B
mins = []
for x in sorted(Path('/data/rs_256/atac_workdir/macs2.narrow.all.frag.aug18').glob('*_peaks.xls')):
    d = pd.read_csv(x, sep='\t', comment='#'); mins.append((x.name[:40], int(d.pileup.min()), float(d.pileup.quantile(0.01))))
print('B. MACS2 all-fragment peaks.xls: (library, minimum pileup, 1st percentile pileup):', mins)
# C
for z, tag in [('/data/rs_256/atac_fastq/fastQC_reports/250310_ATAC_N702_N501_BAP1_MATH1_Ctr1_P100_S1_L006_R1_001_fastqc.zip', 'raw'),
               ('/data/rs_256/atac_workdir/fastqc_trimmed_output/250310_ATAC_N702_N501_BAP1_MATH1_Ctr1_P100_S1_L006_1.paired_fastqc.zip', 'trimmed')]:
    with zipfile.ZipFile(z) as f:
        n = [m for m in f.namelist() if m.endswith('fastqc_data.txt')][0]; t = f.read(n).decode()
    block = t.split('>>Adapter Content')[1].split('>>END_MODULE')[0].strip().splitlines()
    hdr = block[1].lstrip('#').split('\t'); rows = [l.split('\t') for l in block[2:]]
    i = hdr.index('Nextera Transposase Sequence')
    print(f'C. {tag} ctrl1 R1 Nextera adapter %, last position {rows[-1][0]}: {float(rows[-1][i]):.4f}; max {max(float(r[i]) for r in rows):.4f}')
# D
s = pd.read_csv(R / 'library_stats.tsv', sep='\t')
for r in s.itertuples():
    h = json.loads(r.span_hist_30_60); print(f'D. {r.library} fragment counts at 36..48 bp: {h[6:19]}')
# E
d = pd.read_csv(FULL, sep='\t')
for c, a, b in [('chr14', 2_000_000, 4_000_000), ('chr14', 6_000_000, 8_000_000), ('chr14', 2_000_000, 8_000_000), ('chr7', 32_000_000, 34_000_000)]:
    x = d[(d.Peak_Chr == c) & (d.Peak_Start < b) & (d.Peak_End > a)]
    print(f'E. {c}:{a/1e6:.0f}-{b/1e6:.0f} Mb peaks {len(x)}, up {((x.FDR<.05)&(x.Fold>0)).sum()}, down {((x.FDR<.05)&(x.Fold<0)).sum()}')
# F
lib = pd.read_csv(R / 'libsizes.tsv', sep='\t'); L = lib.reads_q15_all / 2
print(f'F. log2(AM/GM library size) = {np.log2(L.mean()/np.exp(np.log(L).mean())):.4f}')
for u in ('fullpeak', 'summit'):
    c = pd.read_csv(R / f'calibration_{u}.tsv.gz', sep='\t'); ok = np.isfinite(c.my_conc_ctrl) & np.isfinite(c.my_conc_mut)
    print(f'F. {u}: median(my - lab) conc ctrl {np.median((c.my_conc_ctrl-c.lab_conc_ctrl)[ok]):.4f}, mut {np.median((c.my_conc_mut-c.lab_conc_mut)[ok]):.4f}')
print('F. non-proper share of MAPQ>=15 reads per library:', dict(zip(lib.library, ((lib.reads_q15_all-lib.reads_q15_proper_all)/lib.reads_q15_all).round(4))))
