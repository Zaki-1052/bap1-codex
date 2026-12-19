# research/reviews/opus_audit/offset_marks/code/build_sets.py
"""Build the list of track sets to audit (offset_marks unit).

Each row is one track in one set. Columns:
  set_id, stage, mark, condition, track, role, batch (pairing key for offsets), batch_source,
  path (the plotted/normalized track), base_path (the track the percentile rule was applied to, if found),
  source (manifest | extra_media).

Sets:
  * every stage x mark in research/manifests/chromatin_tracks.tsv; adult GST split by manifest batch
    (250724, 250917, 260404) and P12 GST kept separate, as the task requests;
  * every ctrl/mut *_rnorm.bw group in /media/rs_256/normalization (top level) that is not already
    in the manifest (RING1B, EZH2, SUZ12, JARID2 at 260430 and 260522; pAG H3K4me3 controls).
Pairing key:
  * manifest batch where it is a collection/run identifier;
  * adult ub/ac/me3/atac ('all' in manifest): public collection_date via public_name
    (H2AK119ubLate{Ctrl,Mut}N etc.), the convention Opus used; numbering identity is checked
    separately (code/numbering_check.py);
  * adult z/zac/zub: 'pooled' primary; flowcell run (variant/results/bam_metadata.tsv) as sensitivity;
  * otherwise 'pooled'.
Base tracks: for X.bam_norm_rnorm.bw the base is X.bam_norm.bw in /media/rs_256/normalization if present;
for the adult H2AK119ub plotted tracks the base is the input of the last run,
/media/rs_256/normalization/H2AK119ub{Ctrl,Mut}N.bw (chained: 8 of 12 were earlier rnorm outputs).
"""
import os, re, sys
import pandas as pd

OUT = sys.argv[1]
MAN = "/data2/codex/research/manifests/chromatin_tracks.tsv"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
VAR = "/data2/codex/research/investigations/variant/results/bam_metadata.tsv"
NORM = "/media/rs_256/normalization"

m = pd.read_csv(MAN, sep="\t", dtype=str).fillna("")
meta = pd.read_csv(META, sep="\t", dtype=str).set_index("public_name")
var = pd.read_csv(VAR, sep="\t", dtype=str).set_index("track")
norm_files = set(os.listdir(NORM))


def base_for(path):
    b = os.path.basename(path)
    if b.endswith(".bam_norm_rnorm.bw"):
        cand = b[: -len("_rnorm.bw")] + ".bw"
        return os.path.join(NORM, cand) if cand in norm_files else ""
    mo = re.fullmatch(r"(H2AK119ub(?:Ctrl|Mut)\d)\.bw", b)
    if mo and path.startswith("/data/rs_256/genomewide_plots/"):
        cand = mo.group(1) + ".bw"
        return os.path.join(NORM, cand) if cand in norm_files else ""
    return ""


PUB = {"ub": ("H2AK119ubLate", "Ctrl", "Mut"), "ac": ("H3K27acLate", "Ctrl", "Mut"),
       "me3": ("H3K27me3Late", "Ctrl", "Mut"), "atac": ("ATAC", "ctrl", "mut")}
# Plotted adult H3K27me3 tracks 1 and 2 are public libraries 2 and 1, in both genotypes (fragment
# correlation, centred within genotype, chr17/18/19: results/me3_numbering_chr*_withingenotype.tsv).
# Numbering for ub (lab_trace chr19_mapping.tsv), ac and ATAC (fragments/results/residual_mapping.tsv)
# is the identity.
ME3_PUBLIC_REPLICATE = {"1": "2", "2": "1", "3": "3", "4": "4"}

rows = []
for _, r in m.iterrows():
    if r.stage == "adult" and r.mark == "gst":
        set_id = f"adult_gst_{r.batch}"
    else:
        set_id = f"{r.stage}_{r.mark}"
    batch, bsrc, sens = r.batch, "manifest", ""
    if r.stage == "adult" and r.mark in PUB:
        pre, gc, gm = PUB[r.mark]
        rep = ME3_PUBLIC_REPLICATE[r.replicate] if r.mark == "me3" else r.replicate
        name = f"{pre}{gc if r.condition == 'ctrl' else gm}{rep}"
        if name not in meta.index:
            raise SystemExit(f"public name missing: {name}")
        batch, bsrc = meta.loc[name, "collection_date"], f"public_metadata:{name}"
    elif r.batch in ("all", "main", "proxy", "ref"):
        batch, bsrc = "pooled", f"manifest:{r.batch}"
    if r.stage == "adult" and r.mark in ("z", "zac", "zub"):
        sens = var.loc[r.track, "flowcell_lane"].rsplit(":", 1)[0]
    rows.append(dict(set_id=set_id, stage=r.stage, mark=r.mark, condition=r.condition, track=r.track,
                     replicate=r.replicate, role=r.role, batch=batch, batch_source=bsrc, batch_sensitivity=sens,
                     path=r.path, base_path=base_for(r.path), source="manifest"))

# extra ctrl/mut rnorm groups at the top level of /media/rs_256/normalization
have = set(m.path)
pat = re.compile(r"sorted_(\d{6})_index_(\d+)_Bap1(?:_)?Math1_adult_(ctrl|mut)(?:_(\d))?_([A-Za-z0-9]+)_S\d+(?:_L\d+)?_aligned_reads\.bam_norm_rnorm\.bw")
for f in sorted(norm_files):
    p = os.path.join(NORM, f)
    if p in have or not f.endswith("_rnorm.bw"):
        continue
    mo = pat.fullmatch(f)
    if mo:
        date, idx, cond, rep, mark = mo.groups()
        rows.append(dict(set_id=f"extra_{mark}_{date}", stage="adult", mark=mark, condition=cond,
                         track=f"extra_{mark}_{cond}_{date}_idx{idx}", replicate=rep or idx, role="extra",
                         batch=date, batch_source="filename", batch_sensitivity="", path=p,
                         base_path=base_for(p), source="extra_media"))
    elif "pAG" in f and "H3K4me3" in f:
        rows.append(dict(set_id="extra_H3K4me3pAG_260404", stage="adult", mark="H3K4me3pAG", condition="ctrl",
                         track="extra_" + ("pAGnew" if "new" in f else "pAGold"), replicate="1", role="extra",
                         batch="260404", batch_source="filename", batch_sensitivity="", path=p,
                         base_path=base_for(p), source="extra_media"))
    else:
        stem = f.replace("_rnorm.bw", ".bw")
        same_name = [q for q in have if os.path.basename(q) == f]
        if same_name:
            why = f"same file name as manifest track {same_name[0]} (byte identity checked in code/md5_copies.py)"
        elif re.fullmatch(r"H2AK119ub(Ctrl|Mut)\d_rnorm\.bw", f):
            why = "last-run output for adult H2AK119ub; manifest uses /data/rs_256/genomewide_plots copy (md5 checked)"
        elif "noRx" in f or "PRC1inhibit" in f:
            why = "treatment set (noRx vs PRC1 inhibitor), not a Bap1 genotype contrast"
        else:
            why = "unclassified"
        print("skipped:", f, "|", why)

S = pd.DataFrame(rows)
for p in list(S.path) + [b for b in S.base_path if b]:
    if not os.path.exists(p):
        raise SystemExit(f"missing file {p}")
S.to_csv(OUT, sep="\t", index=False)
print(S.groupby("set_id").agg(n=("track", "size"), ctrl=("condition", lambda x: (x == "ctrl").sum()),
                              mut=("condition", lambda x: (x == "mut").sum()),
                              base=("base_path", lambda x: (x != "").sum()),
                              batches=("batch", lambda x: ",".join(sorted(set(x))))).to_string())
