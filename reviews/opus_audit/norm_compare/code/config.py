# research/reviews/opus_audit/norm_compare/code/config.py
"""Shared paths and library tables for the retrospective-normalization comparison (unit norm_compare).

Conventions used everywhere in this unit
----------------------------------------
* A normalization method assigns each library l a log2 scale a_l such that the normalized
  count of any region is  count / N_l * 2**a_l , where N_l is the depth: unique (adult) or all
  (ESC, to match the ChIP-Rx benchmark) fragments with a readable midpoint. Depth itself is a_l = 0.
* The genotype offset of a method on a collection date (adult) or submission pair (ESC) is
  S = mean_mut(a) - mean_ctrl(a). Every class-level genotype effect under that method equals
  the depth-scale (share) effect plus S, because each method rescales whole libraries.
* S > 0 means the method implies more total mark per mutant library than the depth scale does.
"""
from pathlib import Path

import pandas as pd

UNIT = Path("/data2/codex/research/reviews/opus_audit/norm_compare")
SCRATCH = Path("/data2/codex/work/scratch/opus_audit/norm_compare")
COUNTS = SCRATCH / "counts"
MASKS = SCRATCH / "masks"

BIN = 50
KB = 1000
CHROMS = [f"chr{i}" for i in range(1, 20)]

# adult cerebellum
LABELS_ADULT = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
CLASSES_ADULT = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
FRAG_DIRS = {"H2AK119ub": Path("/data2/codex/work/retained/fragments"),
             "H3K27ac": Path("/data2/codex/work/retained/fragments"),
             "H3K27me3": Path("/data2/codex/work/retained/opus/fragments_me3_adult")}
PEAKS_ADULT = {
    "H2AK119ub": {k: Path(f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed") for k in ["up", "down", "invariant"]},
    "H3K27ac": {k: Path(f"/data2/codex/repos/early-modality/data/fullpeak/K27ac_fullpeak_{k}.bed") for k in ["up", "down", "invariant"]},
    "H3K27me3": {k: Path(f"/data2/codex/repos/early-modality/data/fullpeak/K27me3_fullpeak_{k}.bed") for k in ["up", "down", "invariant"]},
}
TRACKS = Path("/data/rs_256/genomewide_plots")
HOX = Path("/data2/codex/research/investigations/ub_composition/other_assays/results/hox_regions.tsv")
IGG = {"IgG1": Path("/data2/codex/repos/new/igv/IgGnegCtrl1.bw"), "IgG2": Path("/data2/codex/repos/new/igv/IgGnegCtrl2.bw")}
ECOLI = Path("/data2/codex/research/investigations/ub_composition/spike/results/expansion/per_library_log2.tsv")
LAB_MASK = Path("/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed")

# ESC benchmark (Conway et al. 2021, GSE162739, as sampled and aligned by Astra)
LABELS_ESC = Path("/data2/codex/work/scratch/opus/esc_control/esc_labels_50bp.npz")
CLASSES_ESC = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
ESC_ALIGNED = Path("/data2/codex/work/retained/polycomb/conway/full/aligned")
ESC_SCALES = Path("/data2/codex/research/investigations/polycomb/results/conway_ev_scales.tsv")
ESC_PEAKS = {"ub": [Path("/data2/codex/work/retained/polycomb/conway/peaks/GSM4958805.bed.gz"),   # WT H2AK119ub1 (non-vector)
                    Path("/data2/codex/work/retained/polycomb/conway/peaks/GSM4958806.bed.gz")],  # KO clone1 H2AK119ub1
             "tri": [Path("/data2/codex/work/retained/polycomb/conway/peaks/GSM4958808.bed.gz"),  # WT H3K27me3
                     Path("/data2/codex/work/retained/polycomb/conway/peaks/GSM4958809.bed.gz")]}  # KO clone1 H3K27me3


def adult_libraries():
    m = pd.read_csv(META, sep="\t", dtype=str)
    rows = []
    for mark, prefix in [("H2AK119ub", "H2AK119ubLate"), ("H3K27ac", "H3K27acLate"), ("H3K27me3", "H3K27me3Late")]:
        sub = m[m.public_name.str.startswith(prefix)]
        for r in sub.itertuples():
            p = FRAG_DIRS[mark] / f"{r.run_accession}.parquet"
            if not p.exists():
                raise FileNotFoundError(p)
            rows.append(dict(system="adult", mark=mark, name=r.public_name, run=r.run_accession, path=str(p),
                             unit=r.collection_date, genotype="mut" if "Mut" in r.public_name else "ctrl",
                             sex=r.sex, age=r.age))
    df = pd.DataFrame(rows)
    expect = {"H2AK119ub": 12, "H3K27ac": 10, "H3K27me3": 8}
    got = df.groupby("mark").size().to_dict()
    if got != expect:
        raise RuntimeError(f"adult library counts {got} != {expect}")
    return df


def esc_libraries():
    s = pd.read_csv(ESC_SCALES, sep="\t")
    if len(s) != 14:
        raise RuntimeError("expected 14 ESC EV libraries")
    rows = []
    for r in s.itertuples():
        if r.mark not in ("ub", "tri", "input", "di"):
            continue
        rows.append(dict(system="esc", mark={"ub": "H2AK119ub", "tri": "H3K27me3", "input": "input", "di": "H3K36me2"}[r.mark],
                         name=r.title, run=r.run_accession, path=str(ESC_ALIGNED / f"{r.run_accession}.parquet"),
                         unit=f"pair{r.rep}", genotype="mut" if r.cell == "vec_ko" else "ctrl", sex="NA", age="NA",
                         fly_only=r.fly_only, mouse_only=r.mouse_only, autosomes=r.autosomes, input_gsm=r.input_gsm,
                         gsm=r.gsm))
    return pd.DataFrame(rows)


def all_libraries(include_k36=False):
    """H3K36me2 ESC libraries (null control, calibrated change +0.09/-0.08) are added only on request, so
    the primary run (40 libraries) is unchanged."""
    e = esc_libraries()
    if not include_k36:
        e = e[e.mark != "H3K36me2"]
    return pd.concat([adult_libraries(), e], ignore_index=True)
