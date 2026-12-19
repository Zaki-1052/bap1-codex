# research/reviews/opus_audit/me3_matching/code/make_manifest.py
"""Library manifest for the me3_matching audit (adult H3K27me3 outcome; covariate assays)."""
from pathlib import Path
import re
import pandas as pd

META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
OUT = Path(__file__).resolve().parents[1] / "manifests/libraries.tsv"
meta = pd.read_csv(META, sep="\t", dtype=str)
rows = []
for r in meta.itertuples():
    n = r.public_name
    if re.match(r"^H3K27me3Late(Ctrl|Mut)\d$", n):
        assay, stage, path = "H3K27me3", "adult", f"/data2/codex/work/retained/opus/fragments_me3_adult/{r.run_accession}.parquet"
    elif re.match(r"^(H2AK119ub|H3K27ac)Late(Ctrl|Mut)\d$", n):
        assay, stage, path = n.split("Late")[0], "adult", f"/data2/codex/work/retained/fragments/{r.run_accession}.parquet"
    elif re.match(r"^H3K4me3(Ctrl|Mut)\d$", n):
        assay, stage, path = "H3K4me3", "adult", f"/data2/codex/work/retained/fragments/{r.run_accession}.parquet"
    elif re.match(r"^(H2AK119ub|H3K27ac|H3K27me3)Early(Ctrl|Mut)\d$", n):
        assay, stage, path = n.split("Early")[0], "P12", f"/data2/codex/work/retained/opus/fragments/{n}.parquet"
    else:
        continue
    if not Path(path).exists():
        raise FileNotFoundError(path)
    rows.append(dict(library=n, assay=assay, stage=stage, genotype="mut" if "Mut" in n else "ctrl",
                     date=r.collection_date, sex=r.sex, age=r.age, srr=r.run_accession, path=path))
M = pd.DataFrame(rows).sort_values(["stage", "assay", "genotype", "library"])
M.to_csv(OUT, sep="\t", index=False)
print(M.groupby(["stage", "assay", "genotype"]).size())
