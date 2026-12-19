# research/reviews/opus_audit/upstream/code/inline_checks.py
"""Consolidated identity and provenance checks for the upstream audit (items 1, 2, 3, 4, 6).
Re-runs, with a saved log, the checks first done interactively:
  A. Astra adult public-read parquets (work/retained/fragments): sha256 vs *_complete.json receipts,
     label, route, read counts, proper-pair and MAPQ>=30 fractions, median span, fastp q30, duplication,
     and a sex check (chrY/chrX proper-pair ratio from the receipts) against public metadata sex.
  B. Opus lab-BAM sources (jobs*.txt): BAM header reference and bowtie2 input FASTQs, filters,
     samtools idxstats chrY/chrX ratio vs public metadata sex (P12), file-name/genotype consistency.
  C. Adult H3K27me3 fragment copies (work/retained/opus/fragments_me3_adult) vs Astra polycomb originals.
  D. Peaks inside the Math1-Cre regions: consensus control sets, per-library calls, DiffBind overlays.
  E. md5 of duplicate copies of consensus and DiffBind BEDs.
Outputs: results/inline_checks_*.tsv
"""
import glob
import hashlib
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = Path(__file__).resolve().parents[1] / "results"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
REC = Path("/data2/codex/research/investigations/fragments/results")
PUB = Path("/data2/codex/work/retained/fragments")
SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
JOBS = ["/data2/codex/work/retained/opus/fragments/jobs.txt", "/data2/codex/work/retained/opus/fragments/jobs2.txt"]
SUB = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles")
EPI = SUB / "consensus" / "Epi"
CRE = pd.read_csv("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed", sep="\t", header=None,
                  names=["chrom", "start", "end", "name"])


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def part_a(meta):
    rows = []
    for _, r in meta[meta.public_name.str.match(r"^(H2AK119ubLate|H3K27acLate|H3K27me1Late|H3K4me3)")].iterrows():
        c = REC / f"{r.run_accession}_complete.json"
        t = REC / f"{r.run_accession}_trim.json"
        p = PUB / f"{r.run_accession}.parquet"
        if not c.exists():
            rows.append({"run": r.run_accession, "label": r.public_name, "receipt": "missing"})
            continue
        cj, tj = json.loads(c.read_text()), json.loads(t.read_text())
        b = tj["summary"]["before_filtering"]
        rows.append({
            "run": r.run_accession, "label": r.public_name, "receipt_label_ok": cj["label"] == r.public_name,
            "date": r.collection_date, "meta_sex": r.sex, "route": cj["source"],
            "parquet_sha256_matches_receipt": sha256(p) == cj["sha256"] if p.exists() else None,
            "raw_pairs": cj["raw_pairs"], "proper_frac": cj["proper"] / cj["all_pairs"],
            "autosomal_proper": cj["autosomes"], "mapq30_frac": cj["mapq30"] / cj["autosomes"],
            "median_span": cj["median_length"], "fastp_q30": b["q30_rate"], "fastp_read1_len": b.get("read1_mean_length"),
            "fastp_dup_rate": tj["duplication"]["rate"], "chrY_over_chrX": cj["sex_y"] / cj["sex_x"],
            "sex_call": "male" if cj["sex_y"] / cj["sex_x"] > 0.08 else "female"})
    a = pd.DataFrame(rows)
    a["sex_ok"] = a.sex_call == a.meta_sex
    a.to_csv(OUT / "inline_checks_A_public_parquets.tsv", sep="\t", index=False)
    print("A. public-read parquets:", len(a), "| sha256 ok:", int(a.parquet_sha256_matches_receipt.sum()),
          "| label ok:", int(a.receipt_label_ok.sum()), "| sex ok:", int(a.sex_ok.sum()))
    print(a[a.label.str.startswith("H2AK119ub")][["label", "date", "route", "proper_frac", "mapq30_frac", "median_span",
                                                  "fastp_q30", "fastp_dup_rate", "chrY_over_chrX", "meta_sex", "sex_ok"]].round(4).to_string(index=False))


def part_b(meta):
    m = meta.set_index("public_name")
    rows = []
    for j in JOBS:
        for line in Path(j).read_text().split("\n"):
            if not line.strip():
                continue
            bam, out = line.split()
            hdr = subprocess.run([SAMTOOLS, "view", "-H", bam], capture_output=True, text=True, check=True).stdout
            pg = [l for l in hdr.split("\n") if l.startswith("@PG") and "bowtie2" in l]
            cl = pg[0] if pg else ""
            ref = re.search(r"-x (\S+)", cl)
            fq1 = re.search(r"-1 (\S+)", cl)
            filt = [l for l in hdr.split("\n") if "-f 3" in l]
            idx = subprocess.run([SAMTOOLS, "idxstats", bam], capture_output=True, text=True, check=True).stdout
            st = {x.split("\t")[0]: int(x.split("\t")[2]) for x in idx.strip().split("\n")}
            name = out.replace(".parquet", "")
            bamname = Path(bam).name
            fqname = Path(fq1.group(1)).name if fq1 else ""
            g_bam = "mut" if re.search("mut", bamname, re.I) else "ctrl"
            g_fq = "mut" if re.search("mut", fqname, re.I) else "ctrl"
            g_out = "mut" if re.search("mut", name, re.I) else "ctrl"
            rep_bam = re.search(r"(ctrl|mut)_(\d)", bamname)
            rep_fq = re.search(r"(ctrl|mut)_(\d)", fqname)
            ratio = st["chrY"] / st["chrX"]
            sex = "male" if ratio > 0.08 else "female"
            pub = name if name in m.index else None
            rows.append({"out": name, "bam": bam, "reference": ref.group(1) if ref else None, "fastq1": fqname,
                         "proper_pair_filter_f3": bool(filt), "genotype_consistent": g_bam == g_fq == g_out,
                         "replicate_consistent": (rep_bam.group(0) == rep_fq.group(0)) if rep_bam and rep_fq else None,
                         "chrY_over_chrX": ratio, "sex_call": sex,
                         "meta_sex": m.loc[pub, "sex"] if pub else "not public",
                         "meta_date": m.loc[pub, "collection_date"] if pub else "not public"})
    b = pd.DataFrame(rows)
    b["sex_ok"] = np.where(b.meta_sex == "not public", None, b.sex_call == b.meta_sex)
    b.to_csv(OUT / "inline_checks_B_lab_bams.tsv", sep="\t", index=False)
    print("\nB. lab BAMs:", len(b), "| references:", b.reference.unique().tolist())
    print(b[["out", "fastq1", "genotype_consistent", "replicate_consistent", "chrY_over_chrX", "sex_call", "meta_sex", "meta_date", "sex_ok"]].round(4).to_string(index=False))


def part_c():
    rows = []
    for f in sorted(glob.glob("/data2/codex/work/retained/opus/fragments_me3_adult/*.parquet")):
        o = Path("/data2/codex/work/retained/polycomb/fragments") / Path(f).name
        rows.append({"file": f, "polycomb_copy": str(o), "exists": o.exists(),
                     "identical_sha256": sha256(f) == sha256(o) if o.exists() else None,
                     "rows": pq.ParquetFile(f).metadata.num_rows})
    c = pd.DataFrame(rows)
    c.to_csv(OUT / "inline_checks_C_me3_adult_copies.tsv", sep="\t", index=False)
    print("\nC. adult H3K27me3 fragment copies:\n", c.to_string(index=False))


def in_cre(df):
    n = {}
    for r in CRE.itertuples():
        n[r.name] = int(((df.chrom == r.chrom) & (df.end > r.start) & (df.start < r.end)).sum())
    return n


def part_d():
    rows = []
    for f in sorted(EPI.glob("*.bed")):
        d = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
        rows.append({"set": "Epi consensus", "file": f.name, **in_cre(d)})
    for f in sorted(SUB.glob("*.bed")):
        if f.name.startswith("._") or f.stat().st_size == 0 or re.search(r"P12|early|230815", f.name, re.I):
            continue
        if not re.search(r"H3K27me3|H3K27ac|H3K4me3|H2AK119ub|ATAC", f.name):
            continue
        d = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
        rows.append({"set": "per-library call", "file": f.name, **in_cre(d)})
    for k in ["up", "down", "invariant"]:
        f = Path(f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed")
        d = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
        rows.append({"set": "DiffBind overlay", "file": f.name, **in_cre(d)})
    dd = pd.DataFrame(rows)
    dd.to_csv(OUT / "inline_checks_D_cre_peaks.tsv", sep="\t", index=False)
    print("\nD. peaks overlapping Cre regions:\n", dd.groupby("set")[CRE.name.tolist()].agg(["min", "max", "sum"]).to_string())
    print(dd[dd.set != "per-library call"].to_string(index=False))


def part_e():
    pairs = [("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27me3_ctrl.bed",
              "/data2/rs_256/hic/cool/paper/reference/peaks/consensus/Epi/K27me3_ctrl.bed"),
             ("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed",
              "/data2/rs_256/hic/cool/paper/reference/peaks/consensus/Epi/K27ac_ctrl.bed"),
             ("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K119ub_ctrl.bed",
              "/data2/rs_256/hic/cool/paper/reference/peaks/consensus/Epi/K119ub_ctrl.bed"),
             ("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K119ub_ctrl.bed",
              "/data2/codex/repos/emseq-repo/data/diffbind/K119ub_ctrl.bed"),
             ("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed",
              "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/adult_DPA/fullpeak_summits/adult_H2AK119ub_fullpeak_up.bed"),
             ("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_down.bed",
              "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/adult_DPA/fullpeak_summits/adult_H2AK119ub_fullpeak_down.bed")]
    rows = [{"a": a, "b": b, "md5_a": md5(a), "md5_b": md5(b), "identical": md5(a) == md5(b)} for a, b in pairs]
    e = pd.DataFrame(rows)
    e.to_csv(OUT / "inline_checks_E_copies.tsv", sep="\t", index=False)
    print("\nE. copies:\n", e[["a", "b", "identical"]].to_string(index=False))


def main():
    meta = pd.read_csv(META, sep="\t", dtype=str)
    part_a(meta)
    part_b(meta)
    part_c()
    part_d()
    part_e()


if __name__ == "__main__":
    main()
