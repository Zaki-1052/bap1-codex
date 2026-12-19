# research/reviews/opus_audit/genotype_sweep_chromatin/inventory.py
"""Inventory of Bap1 Math1-Cre chromatin libraries for the floxed-exon genotype sweep.

Writes libraries.tsv: one row per library and source, with the genotype label from the file
name, mark, stage, sequencing batch (6-digit prefix or run), replicate, source type
(bam / bigwig / fastq) and the path. Parquet-based libraries counted by primary Opus
(settle_ctrl3/) are not re-listed here; they are merged by reference in combine.py.

Choice of copies (one canonical file per library):
- ATAC: the indexed sorted_ATAC*.bam copies under /data/rs_256/atac_workdir/aligned.aug10/.
- Adult H2A.Z family: the 34 BAMs matched to numbered lab tracks in
  research/investigations/variant/results/bam_metadata.tsv.
- Early H2A.Z family: the indexed *_early_sorted_2/sorted[/sorted] copies (same naming as the
  early genotype tracks).
- GST-MeCP2, RING1B: lab BAMs in /data2/rs_256/workdir/aligned.aug10/sorted/.
- P12 H2AK119ub, H3K27ac, H3K27me3: lab BAMs in /data2/rs_256/workdir/aligned.aug10/sorted/P12/.
- H2AK119ub_dev (normal-development wild-type controls, not the Bap1 cohort): reference only.
- Bigwig-only libraries (no BAM on EC2): /media/rs_256/normalization/sorted_*Bap1*_norm.bw.
  Bigwigs of libraries that do have BAMs are also listed with role=validation so the bigwig
  proxy can be calibrated against BAM fragment counts.
- 260812 FASTQs in /data/fastq (no alignment on EC2).
"""
import glob
import re
from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parent
NORM = "/media/rs_256/normalization"
rows = []


def add(**k):
    rows.append(k)


# ATAC adult
for p in sorted(glob.glob("/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult*/sorted_ATAC*_aligned_reads.bam")):
    m = re.search(r"sorted_ATAC(ctrl|mut)(\d)_", p)
    add(library=f"ATAC_{m[1]}{m[2]}", mark="ATAC", stage="adult", label=m[1], rep=int(m[2]),
        batch="251126_dir", source="bam", role="primary", path=p)

# Adult H2A.Z family (Astra-matched)
meta = pd.read_csv("/data2/codex/research/investigations/variant/results/bam_metadata.tsv", sep="\t")
mk = {"z": "H2AZ", "zac": "H2AZac", "zub": "H2AZub"}
for r in meta.itertuples():
    add(library=f"{mk[r.mark]}_adult_{r.condition}{r.replicate}", mark=mk[r.mark], stage="adult",
        label=r.condition, rep=int(r.replicate), batch=r.flowcell_lane, source="bam", role="primary", path=r.bam)

# Early H2A.Z family
for p in sorted(glob.glob("/data/rs_256/workdir/aligned.aug10/H2AZ_ctrl_early_sorted_2/sorted/sorted/sorted_H2AZ*_early_aligned_reads.bam")
                + glob.glob("/data/rs_256/workdir/aligned.aug10/H2AZ_mut_early_sorted_2/sorted/sorted_H2AZ*_early_aligned_reads.bam")):
    m = re.search(r"sorted_(H2AZ|H2AZac|H2AZub)_(ctrl|mut)_(\d)_early", p)
    add(library=f"{m[1]}_early_{m[2]}{m[3]}", mark=m[1], stage="P12_early", label=m[2], rep=int(m[3]),
        batch="early_dir", source="bam", role="primary", path=p)

# GST-MeCP2
for p in sorted(glob.glob("/data2/rs_256/workdir/aligned.aug10/sorted/2*_GST-MeCP2_*_aligned_reads.bam")):
    m = re.search(r"/(\d{6})_index_(\d+)_Bap1_Math1_(P90|adult|P13|P12)_(ctrl|mut)(\d)_GST", p)
    stage = {"P90": "adult", "adult": "adult", "P13": "P13", "P12": "P12"}[m[3]]
    add(library=f"GST_{m[1]}_i{m[2]}_{stage}_{m[4]}{m[5]}", mark="GST-MeCP2", stage=stage, label=m[4],
        rep=int(m[5]), batch=m[1], source="bam", role="primary", path=p)

# RING1B lab BAMs
for p in sorted(glob.glob("/data2/rs_256/workdir/aligned.aug10/sorted/sorted_26*_RING1B_*_aligned_reads.bam")):
    m = re.search(r"sorted_(\d{6})_index_(\d+)_Bap1Math1_adult_(ctrl|mut)_RING1B", p)
    add(library=f"RING1B_{m[1]}_i{m[2]}_{m[3]}", mark="RING1B", stage="adult", label=m[3], rep=int(m[2]),
        batch=m[1], source="bam", role="primary", path=p)

# P12 lab BAMs
for p in sorted(glob.glob("/data2/rs_256/workdir/aligned.aug10/sorted/P12/*_aligned_reads.bam")):
    n = Path(p).name
    m = re.search(r"index_(\d+)_early_(ctrl|mut)_(\d)_H2AK119ub", n)
    if m:
        add(library=f"H2AK119ubEarly{m[2].capitalize()}{m[3]}", mark="H2AK119ub", stage="P12", label=m[2],
            rep=int(m[3]), batch="P12_ub", source="bam", role="primary", path=p)
        continue
    m = re.search(r"sorted_(H3K27ac|H3K27me3)Early(Ctrl|Mut)(\d)_(SRR\d+)", n)
    add(library=f"{m[1]}Early{m[2]}{m[3]}", mark=m[1], stage="P12", label=m[2].lower(), rep=int(m[3]),
        batch=f"P12_{m[1]}", source="bam", role="primary", path=p)

# Normal-development wild-type H2AK119ub (Parmar et al.), reference only
for p in sorted(glob.glob("/data/rs_256/workdir/aligned.aug10/H2AK119ub_dev/sorted_H2AK119ub_ctrl_*_aligned_reads.bam")):
    m = re.search(r"ctrl_(\d)_(early|late)", p)
    add(library=f"H2AK119ub_WTdev_{m[2]}{m[1]}", mark="H2AK119ub_WTdev", stage=m[2], label="wt_dev",
        rep=int(m[1]), batch="Parmar_dev", source="bam", role="reference_external", path=p)

# Bigwigs: Bap1 Math1 libraries in /media/rs_256/normalization
bam_keys = {Path(r["path"]).name.replace("sorted_", "").replace("_aligned_reads.bam", "") for r in rows}
for p in sorted(glob.glob(f"{NORM}/sorted_*_aligned_reads.bam_norm.bw")):
    n = Path(p).name
    if not re.search(r"Bap1|BAP1|Math1|H2AZ", n):
        continue
    key = n.replace("sorted_", "").replace("_aligned_reads.bam_norm.bw", "")
    m = re.search(r"(\d{6})_index_(\d+)_Bap1_?Math1_(?:(adult|P90|P12|P13)_)?(?:pAG_(?:new|old)_)?(ctrl|mut)_?(\d)?_(.+?)_S\d+", n)
    if m:
        batch, idx, stage, lab, rep, mark = m[1], m[2], m[3] or "adult", m[4], m[5] or "", m[6]
        stage = {"P90": "adult"}.get(stage, stage)
        lib = f"{mark}_{batch}_i{idx}_{stage}_{lab}{rep}"
    else:
        m = re.search(r"sorted_(H2AZ|H2AZac|H2AZub)_(ctrl|mut)_(\d)_(early|late)", n)
        if not m:
            raise SystemExit(f"unparsed bigwig name {n}")
        mark, lab, rep, stg = m[1], m[2], m[3], m[4]
        batch, idx, stage = f"H2AZ_{stg}", "", {"early": "P12_early", "late": "adult"}[stg]
        lib = f"{mark}_{'early' if stg == 'early' else 'adult'}_{lab}{rep}"
    has_bam = any(key.endswith(b) or b.endswith(key) for b in bam_keys) or mark.startswith("H2AZ") \
        or mark.startswith("GST") or (mark == "RING1B" and batch in ("260810", "260430"))
    add(library=lib, mark=mark.replace("GST-MeCP2", "GST-MeCP2"), stage=stage, label=lab,
        rep=int(rep) if rep else int(idx), batch=batch, source="bigwig",
        role="validation" if has_bam else "primary", path=p)

# 260812 FASTQs
fq = sorted(glob.glob("/data/fastq/260812_index_*_R1_001.fastq.gz"))
groups = {}
for p in fq:
    m = re.search(r"260812_index_(\d+)_(Bap1|PRC1)_(Crtl|mut)_(H2AK119ub|H3K27ac|H3K27me3)_S\d+_(L00\d)_R1", p)
    groups.setdefault((m[1], m[2], m[3], m[4]), []).append(p)
for (idx, line, lab, mark), ps in groups.items():
    lab = "ctrl" if lab == "Crtl" else "mut"
    add(library=f"{mark}_260812_i{idx}_{line}_{lab}", mark=mark, stage="unknown", label=lab, rep=int(idx),
        batch=f"260812_{line}", source="fastq", role="primary", path=";".join(ps))

df = pd.DataFrame(rows)
df.to_csv(OUT / "libraries.tsv", sep="\t", index=False)
print(df.groupby(["source", "role", "mark", "stage"]).size().to_string())
print("total", len(df))
