# research/reviews/opus_audit/atac_counts/code/consensus_rules.py
"""Which consensus rule produced (a) the 75,867-region DiffBind table and (b) the Methods-style Epi/ATAC_{ctrl,mut}.bed?
Run after provenance.py (uses its scratch peak files, including the 250310 Ctr2 peaks rebuilt from MACS2 peaks.xls).
Exact interval identity is tested with the table's Peak_Start used as-is (DiffBind reads BED starts without shifting).
"""
import io, subprocess
from pathlib import Path
import pandas as pd

SCR = Path('/data2/codex/work/scratch/opus_audit/atac_counts/provenance')
BT = '/data2/codex/work/environments/mariner_env/bin/bedtools'
S = Path('/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles')
EPI = S / 'consensus/Epi'
FULL = '/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt'
R = Path(__file__).resolve().parents[1] / 'results'

def sh(c): return subprocess.run(c, shell=True, check=True, capture_output=True, text=True).stdout
def bed(txt): return pd.read_csv(io.StringIO(txt), sep='\t', header=None, usecols=[0, 1, 2]) if txt.strip() else pd.DataFrame(columns=[0, 1, 2])
def keys(d): return set(d[0].astype(str) + ':' + d[1].astype(str) + '-' + d[2].astype(str))
def mi(files, k=2):
    return bed(sh(f"{BT} multiinter -i {' '.join(map(str, files))} | awk '$4>={k}' | cut -f1-3 | {BT} merge -i -"))

ctrl = sorted(p for p in S.glob('*ATAC*Ctr*subtracted.bed') if not p.name.startswith('._')); mut = sorted(p for p in S.glob('*ATAC*[mM]ut*subtracted.bed') if not p.name.startswith('._'))  # skip macOS AppleDouble stubs
c2 = SCR / 'ctrl2_rebuilt_subtracted.bed'; assert c2.exists() and len(ctrl) == 5 and len(mut) == 6
t = pd.read_csv(FULL, sep='\t'); T = set(t.Peak_Chr + ':' + t.Peak_Start.astype(str) + '-' + t.Peak_End.astype(str))
rows = []
cands = {
    'all 12 files, regions in >=2 files, merged': mi(ctrl + [c2] + mut),
    'all 11 files (no Ctr2), regions in >=2 files, merged': mi(ctrl + mut),
    'union of per-condition >=2-file regions, 6 ctrl incl. rebuilt Ctr2': None,
    'union of per-condition >=2-file regions, 5 ctrl': None,
}
uc6 = pd.concat([mi(ctrl + [c2]), mi(mut)]); uc5 = pd.concat([mi(ctrl), mi(mut)])
for nm, d in [('union of per-condition >=2-file regions, 6 ctrl incl. rebuilt Ctr2', uc6), ('union of per-condition >=2-file regions, 5 ctrl', uc5)]:
    p = SCR / 'tmp_union.bed'; d.sort_values([0, 1]).to_csv(p, sep='\t', header=False, index=False)
    cands[nm] = bed(sh(f"sort -k1,1 -k2,2n {p} | {BT} merge -i -"))
for nm, d in cands.items():
    k = keys(d); rows.append(dict(target='75,867-row DiffBind table', rule=nm, n_rule=len(k), identical=len(k & T), table_rows=len(T)))
for cond, files in [('ctrl', ctrl), ('ctrl_with_rebuilt_Ctr2', ctrl + [c2]), ('mut', mut)]:
    d = mi(files); d = d[((d[2] - d[1]) >= 200) & d[0].str.match(r'^chr(\d+|X|Y)$')]
    lab = pd.read_csv(EPI / f"ATAC_{cond.split('_')[0]}.bed", sep='\t', header=None)
    k, kb = keys(d), keys(lab)
    rows.append(dict(target=f"Epi/ATAC_{cond.split('_')[0]}.bed", rule=f'{cond}: >=2 files, merged, width >=200 bp, chr1-19/X/Y',
                     n_rule=len(k), identical=len(k & kb), table_rows=len(kb)))
# DiffBind-style union rule (overlapping peaks from all 12 files merged to their union extent; kept if >=2 files contribute)
du = pd.read_csv(SCR / 'diffbind_like_minOverlap2.bed', sep='\t', header=None)
rows.append(dict(target='75,867-row DiffBind table', rule='union extent of overlapping peaks from 12 files, >=2 files (DiffBind minOverlap=2 style)',
                 n_rule=len(du), identical=len(keys(du) & T), table_rows=len(T)))
# Containment: is each table region entirely inside a candidate interval? (union rule cannot yield regions narrower than its members)
tb = SCR / 'table_regions_asis.bed'
t[['Peak_Chr', 'Peak_Start', 'Peak_End']].sort_values(['Peak_Chr', 'Peak_Start']).to_csv(tb, sep='\t', header=False, index=False)
sx = pd.read_excel('/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx', sheet_name='ATAC_all_annotated')
sb = SCR / 'summit_windows_asis.bed'
sx[['seqnames', 'start', 'end']].sort_values(['seqnames', 'start']).to_csv(sb, sep='\t', header=False, index=False)
allp = SCR / 'all_peaks_12_union.bed'
sh(f"cut -f1-3 {SCR/'all_peaks_tagged.bed.s'} | {BT} merge -i - > {allp}")
cont = {'union extent, >=2 files': SCR / 'diffbind_like_minOverlap2.bed', 'union extent, >=1 file (any peak)': allp}
for nm, d in [('per-condition >=2-file regions union, 6 ctrl', uc6), ('all 12 files, >=2-file regions', cands['all 12 files, regions in >=2 files, merged'])]:
    p = SCR / ('cand_' + str(abs(hash(nm))) + '.bed'); d.sort_values([0, 1]).to_csv(p, sep='\t', header=False, index=False); cont[nm] = p
for q, qn, nq in [(tb, '75,867-row table regions', len(t)), (sb, '80,061 summit-run windows', len(sx))]:
    for nm, p in cont.items():
        n = int(sh(f"{BT} intersect -f 1.0 -u -a {q} -b {p} | wc -l"))
        rows.append(dict(target=qn, rule=f'entirely contained in: {nm}', n_rule=n, identical=None, table_rows=nq))
o = pd.DataFrame(rows); o.to_csv(R / 'consensus_rules.tsv', sep='\t', index=False); print(o.to_string(index=False))
