# research/reviews/opus_audit/atac_counts/code/provenance.py
"""Crosswalk of the adult ATAC DiffBind runs and the peak files behind them.

Read-only on lab files. Writes TSVs to results/ and prints a log.
Checks:
  1. Count total, FDR<0.05, up and down rows in every ATAC DiffBind table found on EC2.
  2. Identify which run each downstream artifact (4K/4L BEDs, plots) uses.
  3. Compare the per-sample MACS2 all-fragment peaks (peaks.xls) with the
     blacklist-subtracted narrowPeak files named in the DiffBind sample sheet.
  4. Rebuild a DiffBind-style consensus (minOverlap=2 over 12 peak files) and
     the Methods-style consensus (>=2 replicates per condition, merged, >=150 bp,
     union) and compare with the 75,867-row table and Epi/ATAC_consensus.bed.
"""
import subprocess, sys, io, datetime
from pathlib import Path
import pandas as pd, numpy as np

OUT = Path(__file__).resolve().parents[1] / 'results'
OUT.mkdir(exist_ok=True)
SCR = Path('/data2/codex/work/scratch/opus_audit/atac_counts/provenance'); SCR.mkdir(parents=True, exist_ok=True)
BT = '/data2/codex/work/environments/mariner_env/bin/bedtools'
FULL = '/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt'
FULLX = '/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_ATAC_annotated.xlsx'
SUMX = '/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx'
SUBDIR = Path('/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles')
XLSDIR = Path('/data/rs_256/atac_workdir/macs2.narrow.all.frag.aug18')
BL = '/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed'
SHEET = '/data2/rs_256/workdir/DPA/samplesheets/ATAC_instance.csv'
CONS = Path('/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus')

def log(*a):
    print(datetime.datetime.now(datetime.timezone.utc).strftime('%H:%M:%S'), *a, flush=True)

def summarize(name, d, fold='Fold', fdr='FDR', chrom=None):
    s = d[d[fdr] < 0.05]
    up, dn = int((s[fold] > 0).sum()), int((s[fold] < 0).sum())
    n = len(d)
    return dict(table=name, rows=n, sig=len(s), up=up, down=dn,
                pct_up=round(100*up/n, 2), pct_down=round(100*dn/n, 2),
                pct_sig=round(100*len(s)/n, 2), up_share_of_sig=round(up/len(s), 3) if len(s) else np.nan,
                median_fold_all=round(float(d[fold].median()), 4),
                width_min=int((d.iloc[:, 2]-d.iloc[:, 1]+1).min()) if chrom is None else np.nan)

def run(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True, **kw).stdout

def main():
    rows = []
    full = pd.read_csv(FULL, sep='\t')
    r = summarize('fullpeak_txt (ap_ml_diffbind.R, summits=TRUE): ' + FULL, full)
    r['width_min'] = int(full.width.min()); r['width_lt150'] = int((full.width < 150).sum())
    rows.append(r)
    fx = pd.read_excel(FULLX, sheet_name='Output')
    r = summarize('fullpeak_xlsx Output sheet: ' + FULLX, fx); r['width_min'] = int((fx.Peak_End-fx.Peak_Start+1).min()); rows.append(r)
    sx = pd.read_excel(SUMX, sheet_name='ATAC_all_annotated')
    r = summarize('summit_xlsx (401 bp windows): ' + SUMX, sx); r['width_min'] = int(sx.width.min()); rows.append(r)
    for f in ['/data2/rs_256/workdir/DPA/original/ATAC_adult_2_BAP1/ATAC_adult_2_BAP1_diffbind_results.txt',
              '/data2/rs_256/workdir/DPA/original/ATAC_summits_adult_BAP1/ATAC_adult_BAP1_diffbind_results.txt']:
        d = pd.read_csv(f, sep='\t', header=None)
        d.columns = ['chr', 'start', 'end', 'width', 'strand', 'Conc', 'Conc_mut', 'Conc_ctrl', 'Fold', 'p', 'FDR']
        r = summarize('older run: ' + f, d); r['width_min'] = int(d.width.min()); rows.append(r)
    runs = pd.DataFrame(rows)
    runs.to_csv(OUT/'runs.tsv', sep='\t', index=False)
    log('runs\n' + runs.drop(columns='table').to_string())
    log('tables:\n' + '\n'.join(runs.table))

    # --- 2. which run does each downstream artifact use?
    def keyset(df, c, s, e):
        return set(df[c].astype(str) + ':' + df[s].astype(int).astype(str) + '-' + df[e].astype(int).astype(str))
    sx_up = sx[(sx.FDR < .05) & (sx.Fold > 0)]; sx_dn = sx[(sx.FDR < .05) & (sx.Fold < 0)]
    # The lab BED exports write the DiffBind GRanges start unchanged (checked: ATAC_up.bed widths are 400 = 401-1), so keys use start as-is
    sx_up_k = set(sx_up.seqnames + ':' + (sx_up.start).astype(str) + '-' + sx_up.end.astype(str))
    sx_dn_k = set(sx_dn.seqnames + ':' + (sx_dn.start).astype(str) + '-' + sx_dn.end.astype(str))
    fs = full.dropna(subset=['Summit_Chr'])
    fu = fs[(fs.FDR < .05) & (fs.Fold > 0)]; fd = fs[(fs.FDR < .05) & (fs.Fold < 0)]
    fu_k = set(fu.Summit_Chr + ':' + (fu.Summit_Start.astype(int)).astype(str) + '-' + fu.Summit_End.astype(int).astype(str))
    fd_k = set(fd.Summit_Chr + ':' + (fd.Summit_Start.astype(int)).astype(str) + '-' + fd.Summit_End.astype(int).astype(str))
    arts = []
    for path in ['/data/rs_256/genomewide_plots/ATAC_up.bed', '/data/rs_256/genomewide_plots/ATAC_down.bed',
                 str(CONS/'adult_DPA/default_summits/ATAC_up.bed'), str(CONS/'adult_DPA/default_summits/ATAC_down.bed'),
                 str(CONS/'adult_DPA/fullpeak_summits/adult_ATAC_summit_up.bed'), str(CONS/'adult_DPA/fullpeak_summits/adult_ATAC_summit_down.bed'),
                 str(CONS/'adult_DPA/fullpeak_summits/adult_ATAC_fullpeak_up.bed'), str(CONS/'adult_DPA/fullpeak_summits/adult_ATAC_fullpeak_down.bed')]:
        b = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2])
        k = set(b[0] + ':' + b[1].astype(str) + '-' + b[2].astype(str))
        fk = set(full.Peak_Chr + ':' + (full.Peak_Start).astype(str) + '-' + full.Peak_End.astype(str))
        arts.append(dict(artifact=path, rows=len(b), unique=len(k),
                         in_summit_run_up=len(k & sx_up_k), in_summit_run_down=len(k & sx_dn_k),
                         in_fullpeak_run_summit_up=len(k & fu_k), in_fullpeak_run_summit_down=len(k & fd_k),
                         in_fullpeak_run_peak=len(k & fk)))
    for m in ['matrix_bullardaddis_blues_h2ak119ub_atac_up.gz', 'matrix_bullardaddis_h2ak119ub_atac_up.gz',
              'matrix_bullardaddis_blue_h2ak119ub_atac_down.gz', 'matrix_bullardaddis_blues_h2ak119ub_atac_down.gz']:
        p = '/data/rs_256/genomewide_plots/heatmap_outputs/' + m
        b = pd.read_csv(p, sep='\t', header=None, usecols=[0, 1, 2], skiprows=1)
        k = set(b[0] + ':' + b[1].astype(str) + '-' + b[2].astype(str))
        arts.append(dict(artifact=p, rows=len(b), unique=len(k), in_summit_run_up=len(k & sx_up_k), in_summit_run_down=len(k & sx_dn_k),
                         in_fullpeak_run_summit_up=len(k & fu_k), in_fullpeak_run_summit_down=len(k & fd_k), in_fullpeak_run_peak=np.nan))
    arts = pd.DataFrame(arts); arts.to_csv(OUT/'artifact_crosswalk.tsv', sep='\t', index=False)
    log('artifacts\n' + arts.to_string())

    # --- 3. per-sample peak files: xls (all-fragment MACS2) vs subtracted narrowPeak
    sheet = pd.read_csv(SHEET, encoding='utf-8-sig')
    pk = []
    for r in sheet.itertuples():
        sub = Path(r.Peaks); base = sub.name.replace('_peaks.narrowPeak_subtracted.bed', '')
        xls = XLSDIR/(base + '_peaks.xls')
        rec = dict(SampleID=r.SampleID, peaks_file=sub.name, subtracted_present=sub.exists(), xls_present=xls.exists())
        if xls.exists():
            hdr = [l for l in open(xls) if l.startswith('#')]
            rec['xls_total_fragments'] = int([l for l in hdr if 'total fragments in treatment' in l][0].split(':')[1])
            rec['xls_d'] = int([l for l in hdr if '# d =' in l][0].split('=')[1])
            rec['xls_cmd_input'] = [l for l in hdr if 'Command line' in l][0].split('-t ')[1].split(' ')[0]
            x = pd.read_csv(xls, sep='\t', comment='#')
            rec['xls_peaks'] = len(x)
            # narrowPeak equivalent of xls rows: BED start = start-1
            xb = SCR/(r.SampleID + '_xls.bed')
            x2 = x[['chr', 'start', 'end', 'name']].copy(); x2['start'] -= 1
            x2.to_csv(xb, sep='\t', header=False, index=False)
            sb = SCR/(r.SampleID + '_xls_subtracted.bed')
            run(f"{BT} subtract -a {xb} -b {BL} > {sb}")
            rec['xls_after_blacklist_subtract'] = int(run(f"wc -l < {sb}"))
            if sub.exists():
                s = pd.read_csv(sub, sep='\t', header=None)
                rec['subtracted_rows'] = len(s)
                xs = pd.read_csv(sb, sep='\t', header=None)
                ks = set(s[0] + ':' + s[1].astype(str) + '-' + s[2].astype(str) + ':' + s[3])
                kx = set(xs[0] + ':' + xs[1].astype(str) + '-' + xs[2].astype(str) + ':' + xs[3])
                rec['rows_identical_coords_and_name'] = len(ks & kx)
            else:
                # rebuild missing file from xls: narrowPeak 10 columns
                nb = x[['chr', 'start', 'end', 'name']].copy(); nb['start'] -= 1
                nb['score'] = (x['-log10(qvalue)']*10).astype(int); nb['strand'] = '.'
                nb['fe'] = x['fold_enrichment']; nb['p'] = x['-log10(pvalue)']; nb['q'] = x['-log10(qvalue)']
                nb['summit'] = x['abs_summit'] - x['start']
                rb = SCR/(r.SampleID + '_rebuilt_narrowPeak.bed'); nb.to_csv(rb, sep='\t', header=False, index=False)
                run(f"{BT} subtract -a {rb} -b {BL} > {SCR/(r.SampleID + '_rebuilt_subtracted.bed')}")
        elif sub.exists():
            rec['subtracted_rows'] = len(pd.read_csv(sub, sep='\t', header=None))
        pk.append(rec)
    pk = pd.DataFrame(pk); pk.to_csv(OUT/'peak_files.tsv', sep='\t', index=False)
    log('peak files\n' + pk.to_string())

    # --- 4. consensus rebuilds
    files = {}
    for r in sheet.itertuples():
        p = Path(r.Peaks)
        files[r.SampleID] = p if p.exists() else SCR/(r.SampleID + '_rebuilt_subtracted.bed')
        assert files[r.SampleID].exists(), files[r.SampleID]
    # DiffBind-like: union of all peaks, merged where overlapping; keep merged intervals touched by >=2 samples
    cat = SCR/'all_peaks_tagged.bed'
    with open(cat, 'w') as fh:
        for sid, p in files.items():
            d = pd.read_csv(p, sep='\t', header=None, usecols=[0, 1, 2])
            d[3] = sid; d.to_csv(fh, sep='\t', header=False, index=False)
    run(f"sort -k1,1 -k2,2n {cat} > {cat}.s")
    merged = pd.read_csv(io.StringIO(run(f"{BT} merge -i {cat}.s -c 4 -o count_distinct")), sep='\t', header=None, names=['chr', 's', 'e', 'nsamp'])
    cons = []
    for mo in [1, 2, 3]:
        m = merged[merged.nsamp >= mo]
        cons.append(dict(rule=f'DiffBind-like merge of 12 files, minOverlap={mo}', n=len(m), n_autosome=int(m.chr.str.match(r'^chr\d+$').sum()),
                         n_lt150=int(((m.e-m.s) < 150).sum())))
    m2 = merged[merged.nsamp >= 2]
    m2[['chr', 's', 'e']].to_csv(SCR/'diffbind_like_minOverlap2.bed', sep='\t', header=False, index=False)
    # how many of the 75,867 table peaks coincide exactly with a minOverlap=2 merged interval?
    fk = set(full.Peak_Chr + ':' + (full.Peak_Start-1).astype(str) + '-' + full.Peak_End.astype(str))
    mk = set(m2.chr + ':' + m2.s.astype(str) + '-' + m2.e.astype(str))
    cons.append(dict(rule='table peaks identical to a DiffBind-like minOverlap=2 interval (BED start = Peak_Start-1)', n=len(fk & mk)))
    # Methods-like: per condition multiinter >=2 replicates, merge, >=150 bp, union
    for cond, ids in [('ctrl', [s for s in files if s.startswith('ctrl')]), ('mut', [s for s in files if s.startswith('mut')])]:
        for drop in [None] + ([ 'ctrl2'] if cond == 'ctrl' else []):
            use = [i for i in ids if i != drop]
            mi = run(f"{BT} multiinter -i " + ' '.join(str(files[i]) for i in use))
            mi = pd.read_csv(io.StringIO(mi), sep='\t', header=None, usecols=[0, 1, 2, 3])
            mi = mi[mi[3] >= 2][[0, 1, 2]]
            t = SCR/f'methods_{cond}_{"no_"+drop if drop else "all"}.bed'
            mi.to_csv(t, sep='\t', header=False, index=False)
            mm = pd.read_csv(io.StringIO(run(f"{BT} merge -i {t}")), sep='\t', header=None)
            mm = mm[(mm[2]-mm[1]) >= 150]
            mm.to_csv(t, sep='\t', header=False, index=False)
            cons.append(dict(rule=f'Methods-like {cond}: multiinter>=2 of {len(use)} files, merge, >=150 bp', n=len(mm)))
    for f in ['Epi/ATAC_ctrl.bed', 'Epi/ATAC_mut.bed', 'Epi/ATAC_consensus.bed']:
        d = pd.read_csv(CONS/f, sep='\t', header=None)
        cons.append(dict(rule='lab file ' + f, n=len(d), n_lt150=int(((d[2]-d[1]) < 150).sum())))
    # exact agreement of lab Epi ctrl/mut files with rebuilt ones
    for cond, tag in [('ctrl', 'all'), ('ctrl', 'no_ctrl2'), ('mut', 'all')]:
        a = pd.read_csv(SCR/f'methods_{cond}_{tag}.bed', sep='\t', header=None)
        b = pd.read_csv(CONS/f'Epi/ATAC_{cond}.bed', sep='\t', header=None)
        ka = set(a[0] + ':' + a[1].astype(str) + '-' + a[2].astype(str)); kb = set(b[0] + ':' + b[1].astype(str) + '-' + b[2].astype(str))
        cons.append(dict(rule=f'identical intervals: rebuilt Methods {cond} ({tag}) vs lab Epi/ATAC_{cond}.bed', n=len(ka & kb), n_rebuilt=len(ka), n_lab=len(kb)))
    cons = pd.DataFrame(cons); cons.to_csv(OUT/'consensus_rebuild.tsv', sep='\t', index=False)
    log('consensus\n' + cons.to_string())

if __name__ == '__main__':
    main()
