# research/reviews/opus_audit/coverage_matrix/scope_checks_2.py
"""Second set of read-only scoping checks (added after the advisor review at about 19:25 UTC).

1. Sample columns of every MeCP2-GST DiffBind run.
2. deepTools matrix headers in both genomewide_plots trees: which H2AK119ub track labels they use.
3. SEACR output folders by fragment class, and whether the subtracted developmental H2AK119ub peaks
   equal the all-fragment SEACR calls minus the blacklist.
4. Peak-file and BAM names in the P12 H2AK119ub DiffBind sheet.
5. The kseq_test trimming rule (source lines).
6. Investigation -> review cross-references and FINDINGS links.
Run:
  /data2/codex/work/environments/astra/bin/python -I scope_checks_2.py > logs/scope_checks_2.log 2>&1
"""
import csv
import datetime as dt
import glob
import gzip
import json
import os
import re
import subprocess
import sys

DPA = "/data2/rs_256/workdir/DPA"
RES = "/data2/codex/research"
BEDTOOLS = "/data2/codex/work/environments/mariner_env/bin/bedtools"


def stamp(msg):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {msg}", flush=True)


def mecp2_samples():
    stamp("1. MeCP2-GST DiffBind runs: sample columns")
    for f in sorted(glob.glob(f"{DPA}/MeCP2/*/*_normalized_counts.csv")):
        with open(f) as fh:
            head = next(csv.reader(fh))
        samples = head[6:]
        print(f"MECP2_COUNTS\t{f}\tn={len(samples)}\t{','.join(samples)}")
    for f in sorted(glob.glob(f"{DPA}/MeCP2/*/diffbind_samples_summary.txt")):
        with open(f) as fh:
            print(f"MECP2_SUMMARY\t{f}\t" + " | ".join(l.strip() for l in fh if l.strip()))
    for f in sorted(glob.glob(f"{DPA}/MeCP2/*/*.csv")):
        if f.endswith("_normalized_counts.csv"):
            continue
        with open(f, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
        if rows and "SampleID" in rows[0]:
            ids = [r["SampleID"] for r in rows]
            print(f"MECP2_SHEET\t{f}\tn={len(ids)}\t{','.join(ids)}")


def matrix_labels():
    stamp("2. deepTools matrices: H2AK119ub sample labels")
    roots = ["/data/rs_256/genomewide_plots", "/data2/rs_256/genomewide_plots"]
    n = n_ub = 0
    flagged = []
    for root in roots:
        for f in sorted(glob.glob(f"{root}/**/matrix_*.gz", recursive=True)):
            n += 1
            try:
                with gzip.open(f, "rt") as fh:
                    first = fh.readline()
                labels = json.loads(first[1:]).get("sample_labels", [])
            except Exception as e:  # report unreadable headers, do not hide them
                print(f"MATRIX_UNREADABLE\t{f}\t{type(e).__name__}")
                continue
            ub = [l for l in labels if "H2AK119ub" in l or "h2ak119ub" in l.lower()]
            if ub:
                n_ub += 1
            odd = [l for l in labels if "-ab" in l or "badagreement" in l or l.endswith("ab")]
            if odd:
                flagged.append((f, odd))
    print(f"MATRIX_SCAN\troots={roots}\tmatrices={n}\twith_H2AK119ub_labels={n_ub}\twith_-ab_or_badagreement_labels={len(flagged)}")
    for f, odd in flagged:
        print(f"MATRIX_FLAG\t{f}\t{','.join(odd)}")


def seacr_classes():
    stamp("3. SEACR outputs by fragment class")
    for root in ["/data/rs_256/workdir", "/data2/rs_256/workdir"]:
        for d in ["seacr.aug12", "seacr.aug12.all.frag", "seacr.aug12.dedup", "seacr.aug12.all.frag.dedup"]:
            p = f"{root}/{d}"
            files = sorted(os.listdir(p)) if os.path.isdir(p) else []
            strin = [x for x in files if x.endswith("treat.stringent.sort.bed")]
            print(f"SEACR_DIR\t{p}\tentries={len(files)}\tstringent_sort_beds={len(strin)}")
    bl = "/data/rs_256/workdir/blklist_subtract/250123blacklist.bed"
    for lib in ["sorted_H2AK119ub_ctrl_1_early", "sorted_H2AK119ub_ctrl_1_late", "sorted_H2AK119ub_ctrl_4_late"]:
        src = f"/data/rs_256/workdir/seacr.aug12.all.frag/{lib}_aligned_reads_treat.stringent.sort.bed"
        sub = f"/data/rs_256/workdir/blklist_subtract/subtracted_bedfiles/{lib}_aligned_reads_treat.stringent.sort_subtracted.bed"
        if not (os.path.exists(src) and os.path.exists(sub)):
            print(f"SEACR_MATCH\t{lib}\tmissing src={os.path.exists(src)} sub={os.path.exists(sub)}")
            continue
        out = subprocess.run([BEDTOOLS, "subtract", "-a", src, "-b", bl], check=True, capture_output=True, text=True).stdout
        rebuilt = sorted("\t".join(l.split("\t")[:3]) for l in out.splitlines() if l)
        with open(sub) as fh:
            lab = sorted("\t".join(l.rstrip("\n").split("\t")[:3]) for l in fh if l.strip())
        same = rebuilt == lab
        print(f"SEACR_MATCH\t{lib}\tall_frag_minus_blacklist={len(rebuilt)}\tlab_subtracted={len(lab)}\tidentical_first3cols={same}")
    for f in ["Ring1B_instance.csv", "K119ubsamples_instance.csv", "K27acsamples_instance.csv", "K27me3samples_instance.csv", "P12_K119ubsamples_instance.csv"]:
        with open(f"{DPA}/samplesheets/{f}", newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
        pref = sum(os.path.basename(r["Peaks"].strip()).startswith("sorted_") for r in rows)
        ncol = set()
        for r in rows:
            p = r["Peaks"].strip()
            if os.path.exists(p):
                with open(p) as fh:
                    ncol.add(len(fh.readline().rstrip("\n").split("\t")))
        print(f"PEAKFILES\t{f}\trows={len(rows)}\tpeak_names_with_sorted_prefix={pref}\tpeak_file_column_counts={sorted(ncol)}")


def p12_sheet():
    stamp("4. P12 H2AK119ub sheet: BAM vs peak-file run identifiers")
    with open(f"{DPA}/samplesheets/P12_K119ubsamples_instance.csv", newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            b = os.path.basename(r["bamReads"].strip())
            p = os.path.basename(r["Peaks"].strip())
            sb = re.search(r"_(S\d+_L\d+)_", b)
            sp = re.search(r"_(S\d+_L\d+)_", p)
            print(f"P12SHEET\t{r['SampleID']}\tbam={b}\tpeaks={p}\tbam_run={sb.group(1) if sb else None}\tpeak_run={sp.group(1) if sp else None}")


def kseq_rule():
    stamp("5. kseq_test trimming rule")
    with open("/home/ubuntu/cutruntools/kseq_test.c") as fh:
        for i, l in enumerate(fh, 1):
            if re.search(r"rd_len|default_cut_index =|strlen\(seq->seq.s\)==", l):
                print(f"KSEQ\t{i}\t{l.strip()}")


def investigation_map():
    stamp("6. investigations referenced by reviews (excluding opus_audit) and by FINDINGS.md")
    with open(f"{RES}/FINDINGS.md") as fh:
        findings = fh.read()
    review_files = [p for p in glob.glob(f"{RES}/reviews/**/*", recursive=True)
                    if os.path.isfile(p) and "/opus_audit/" not in p and p.endswith((".md", ".py", ".R", ".sh", ".tsv"))]
    texts = {}
    for p in review_files:
        try:
            with open(p, errors="ignore") as fh:
                texts[p] = fh.read()
        except OSError:
            pass
    for inv in sorted(os.listdir(f"{RES}/investigations")):
        key = f"investigations/{inv}/"
        refs = sorted({p.split("/reviews/")[1].split("/")[0] for p, t in texts.items() if key in t or f"investigations/{inv}'" in t})
        print(f"INVMAP\t{inv}\tFINDINGS_links={findings.count(key)}\treviews={','.join(refs) if refs else 'none'}")


def main():
    stamp("start")
    mecp2_samples()
    matrix_labels()
    seacr_classes()
    p12_sheet()
    kseq_rule()
    investigation_map()
    stamp("done")


if __name__ == "__main__":
    sys.exit(main())
