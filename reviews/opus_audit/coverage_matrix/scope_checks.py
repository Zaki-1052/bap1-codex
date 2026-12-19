# research/reviews/opus_audit/coverage_matrix/scope_checks.py
"""Read-only scoping checks behind the coverage matrix.

Every number cited in README.md and coverage.tsv comes from this script's log.
Inputs are lab files under /data, /data2/rs_256 and repos/ (read only).
Run:
  /data2/codex/work/environments/astra/bin/python -I scope_checks.py > logs/scope_checks.log 2>&1
"""
import csv
import datetime as dt
import glob
import hashlib
import os
import re
import sys

import pandas as pd
import pyBigWig

DPA = "/data2/rs_256/workdir/DPA"
GWP = "/data/rs_256/genomewide_plots"
EM = "/data2/codex/repos/early-modality/data"
RES = "/data2/codex/research"


def stamp(msg):
    print(f"[{dt.datetime.utcnow().strftime('%Y-%m-%d %H:%M:%S')} UTC] {msg}", flush=True)


def sha(path, n=16):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()[:n]


def diffbind_counts(path):
    """Count rows and FDR<0.05 calls by Fold sign. Handles headed and headerless exports."""
    with open(path) as fh:
        first = fh.readline().rstrip("\n").split("\t")
    if "FDR" in first:
        df = pd.read_csv(path, sep="\t")
        fold, fdr = df["Fold"], df["FDR"]
        width = df["width"] if "width" in df else df.iloc[:, 3]
    else:
        # headerless DiffBind report: seqnames start end width strand Conc Conc_mut Conc_ctrl Fold p.value FDR
        df = pd.read_csv(path, sep="\t", header=None)
        assert df.shape[1] == 11, (path, df.shape)
        fold, fdr, width = df[8], df[10], df[3]
    sig = fdr < 0.05
    up = int((sig & (fold > 0)).sum())
    down = int((sig & (fold <= 0)).sum())
    n = len(df)
    return dict(rows=n, mean_width=round(float(width.mean()), 1), sig=int(sig.sum()), up=up, down=down,
                down_over_sig=round(down / max(1, up + down), 4), down_over_rows=round(down / n, 4))


def main():
    stamp("start")
    # 1. DiffBind outputs that are candidates for paper panels and downstream analyses
    runs = {
        "H2AK119ub_adult_original": f"{DPA}/original/H2AK119ub_adult_BAP1/H2AK119ub_adult_BAP1_diffbind_results.txt",
        "H2AK119ub_adult_v2": f"{DPA}/fin_forfigures/H2AK119ub_adult_BAP1_v2/H2AK119ub_adult_BAP1_v2_diffbind_results.txt",
        "H2AK119ub_adult_v3": f"{DPA}/fin_forfigures/H2AK119ub_adult_BAP1_v3/H2AK119ub_adult_BAP1_v3_diffbind_results.txt",
        "H3K27ac_adult": f"{DPA}/fin_forfigures/H3K27ac_adult_BAP1/H3K27ac_adult_BAP1_diffbind_results.txt",
        "H3K27me3_adult": f"{DPA}/fin_forfigures/H3K27me3_adult_BAP1/H3K27me3_adult_BAP1_diffbind_results.txt",
        "H3K4me3_adult_250bp": f"{DPA}/fin_forfigures/H3K4me3_adult_BAP1_250bp/H3K4me3_adult_BAP1_250bp_diffbind_results.txt",
        "RING1B_adult_4pair": f"{DPA}/fin_forfigures/260929_adult_Ring1B/Ring1B_adult_diffbind_results.txt",
        "RING1B_adult_3pair": f"{DPA}/fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep_diffbind_results.txt",
        "RING1B_adult_3pair_ap": f"{DPA}/fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep_diffbind_results_ap.txt",
        "MeCP2GST_adult_filtered_final_Aug": f"{DPA}/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt",
        "MeCP2GST_P12_2v2": f"{DPA}/MeCP2/MeCP2_P12_260528/MeCP2_P12_260528_diffbind_results.txt",
        "MeCP2GST_P13_5v5": f"{DPA}/MeCP2/MeCP2_P13/MeCP2_P13_diffbind_diffbind_results.txt",
        "MeCP2GST_ctrl_adult_vs_young": f"{DPA}/MeCP2/MeCP2_ctrl_adultvsyoung/MeCP2_ctrl_adultvsyoung_diffbind_results.txt",
        "MeCP2GST_mut_adult_vs_young": f"{DPA}/MeCP2/MeCP2_mut_adultvsyoung/MeCP2_mut_adultvsyoung_diffbind_results.txt",
        "MeCP2GST_adult_annotated_Feb_used_by_biomodal": "/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt",
    }
    stamp("DiffBind exports: rows, mean width, FDR<0.05 calls, up (Fold>0), down")
    for name, path in runs.items():
        c = diffbind_counts(path)
        print(f"DIFFBIND\t{name}\t{path}\tsha16={sha(path)}\t" + "\t".join(f"{k}={v}" for k, v in c.items()))

    # 2. Full-peak call BEDs supplied for later analyses
    stamp("full-peak call BEDs (line counts)")
    beds = {}
    for p in sorted(glob.glob(f"{EM}/PI/adult/K119ub_fullpeak_*.bed") + glob.glob(f"{EM}/fullpeak/*.bed")):
        with open(p) as fh:
            beds[os.path.basename(p)] = sum(1 for _ in fh)
        print(f"FULLPEAK\t{os.path.basename(p)}\t{beds[os.path.basename(p)]}")
    up, down, inv = beds["K119ub_fullpeak_up.bed"], beds["K119ub_fullpeak_down.bed"], beds["K119ub_fullpeak_invariant.bed"]
    tot = up + down + inv
    print(f"CHECK\tadult H2AK119ub full-peak down/all = {down}/{tot} = {down / tot:.4f}; down/significant = {down}/{up + down} = {down / (up + down):.4f}")
    print(f"CHECK\tadult H3K27me3 full-peak down vs up = {beds['K27me3_fullpeak_down.bed']} vs {beds['K27me3_fullpeak_up.bed']}")
    print(f"CHECK\tP12 H3K27me3 full-peak down vs up = {beds['P12_H3K27me3_fullpeak_down.bed']} vs {beds['P12_H3K27me3_fullpeak_up.bed']}")

    # 3. DiffBind sample sheets: rows, groups and whether the named BAM and peak files exist on EC2
    stamp("DiffBind sample sheets (csv module, BOM stripped)")
    for f in sorted(glob.glob(f"{DPA}/samplesheets/*.csv")):
        with open(f, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
        conds = {}
        nb = npk = 0
        for r in rows:
            conds[r.get("Condition", "?")] = conds.get(r.get("Condition", "?"), 0) + 1
            if r.get("bamReads") and os.path.exists(r["bamReads"].strip()):
                nb += 1
            if r.get("Peaks") and os.path.exists(r["Peaks"].strip()):
                npk += 1
        print(f"SHEET\t{os.path.basename(f)}\trows={len(rows)}\tconditions={conds}\tbam_on_EC2={nb}\tpeaks_on_EC2={npk}")

    # 4. Track identity: Ctrl5-ab is unreadable; others are byte copies
    stamp("H2AK119ub percentile-track copies")
    for i in range(1, 7):
        for g in ("Ctrl", "Mut"):
            a, b = f"{GWP}/H2AK119ub{g}{i}.bw", f"{GWP}/H2AK119ub{g}{i}-ab.bw"
            same = sha(a, 64) == sha(b, 64)
            try:
                pyBigWig.open(b).close()
                readable = True
            except RuntimeError:
                readable = False
            print(f"TRACK\t{g}{i}\tsize={os.path.getsize(a)}\tab_size={os.path.getsize(b)}\tbyte_identical={same}\tab_readable={readable}")
    a, b = f"{GWP}/H2AK119ubCtrl5.bw", f"{GWP}/H2AK119ubCtrl5ab.bw"
    print(f"TRACK\tCtrl5 vs Ctrl5ab (no hyphen) byte_identical={sha(a, 64) == sha(b, 64)}")

    # 5. Lab CUT&RUN pipeline settings that bear on peak calls (quote lines with file hashes)
    stamp("lab pipeline settings")
    files = {
        "length": "/data2/rs_256/workdir/length",
        "integrated.sh": "/data2/rs_256/workdir/integrated.sh",
        "step2": "/data2/rs_256/workdir/aligned.aug10/integrated.step2.sh",
        "step2_seacronly_ap": "/data2/rs_256/workdir/aligned.aug10/ap_integrated.step2.seacronly.sh",
        "filter_below.awk": "/home/ubuntu/cutruntools/filter_below.awk",
        "diffbind.R": f"{DPA}/diffbind.R",
        "diffbind_summits_false.R": f"{DPA}/diffbind_summits_false.R",
        "diffbind_peaklist_summits_false.R": f"{DPA}/diffbind_peaklist_summits_false.R",
        "blacklist_subtract": "/data/rs_256/workdir/blklist_subtract/subtract_blacklist.sh",
    }
    pat = re.compile(r"bowtie2 |samtools view -bh -f|SIZE=|bam_file=|SEACR_1.1.sh .*stringent|dba\.count|dba\.normalize|minMembers|bedtools subtract|^\d+$")
    for k, p in files.items():
        with open(p) as fh:
            lines = fh.read().splitlines()
        print(f"FILE\t{k}\t{p}\tsha16={sha(p)}")
        for i, line in enumerate(lines, 1):
            if pat.search(line) and not line.lstrip().startswith("#"):
                print(f"  {k}:{i}: {line.strip()[:220]}")
    stamp("done")


if __name__ == "__main__":
    sys.exit(main())
