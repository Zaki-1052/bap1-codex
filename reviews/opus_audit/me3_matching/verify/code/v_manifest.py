# research/reviews/opus_audit/me3_matching/verify/code/v_manifest.py
"""Library manifest for the verification, built from the public metadata (not the auditor's manifest).

Adult H3K27me3 (outcome; pairs by public number), adult H3K27ac and H2AK119ub (held-out covariates),
P12 control H3K27me3 (baseline covariate from other animals).
"""
from pathlib import Path

import pandas as pd

META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
OUT = Path(__file__).resolve().parents[1] / "results" / "v_libraries.tsv"
FR = Path("/data2/codex/work/retained/fragments")
ME3 = Path("/data2/codex/work/retained/opus/fragments_me3_adult")
P12 = Path("/data2/codex/work/retained/opus/fragments")

m = pd.read_csv(META, sep="\t", dtype=str)
rows = []
for r in m.itertuples():
    n = r.public_name
    if n.startswith("H3K27me3Late"):
        path = ME3 / f"{r.run_accession}.parquet"
        assay, stage = "H3K27me3", "adult"
    elif n.startswith("H3K27acLate"):
        path, assay, stage = FR / f"{r.run_accession}.parquet", "H3K27ac", "adult"
    elif n.startswith("H2AK119ubLate"):
        path, assay, stage = FR / f"{r.run_accession}.parquet", "H2AK119ub", "adult"
    elif n.startswith("H3K27me3EarlyCtrl"):
        path, assay, stage = P12 / f"{n}.parquet", "H3K27me3", "P12"
    else:
        continue
    if not path.exists():
        raise FileNotFoundError(path)
    rows.append(dict(library=n, srr=r.run_accession, assay=assay, stage=stage,
                     genotype="mut" if "Mut" in n else "ctrl", date=r.collection_date, sex=r.sex, number=n[-1], path=str(path)))
D = pd.DataFrame(rows).sort_values(["assay", "stage", "genotype", "library"])
D.to_csv(OUT, sep="\t", index=False)
print(D.groupby(["assay", "stage", "genotype"]).size().to_string())
print(D[["library", "date"]].to_string(index=False))
