# research/reviews/opus_audit/norm_compare/verify/code/build_libs.py
"""Library job list for the verify counting pass (run at 20:59 UTC as an inline heredoc; saved here verbatim)."""
import pandas as pd
m = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
rows = []
for mark, pre in [("H2AK119ub", "H2AK119ubLate"), ("H3K27ac", "H3K27acLate"), ("H3K27me3", "H3K27me3Late")]:
    s = m[m.public_name.str.startswith(pre)]
    for r in s.itertuples():
        rows.append(("adult", mark, r.run_accession, r.public_name, r.collection_date))
e = pd.read_csv("/data2/codex/research/investigations/polycomb/results/conway_ev_scales.tsv", sep="\t")
mk = {"ub": "H2AK119ub", "tri": "H3K27me3", "input": "input", "di": "H3K36me2"}
for r in e.itertuples():
    rows.append(("esc", mk[r.mark], r.run_accession, r.title, f"pair{r.rep}"))
df = pd.DataFrame(rows, columns=["system", "mark", "run", "name", "unit"])
df.to_csv("/data2/codex/work/scratch/opus_audit/norm_compare_verify/libs.tsv", sep="\t", index=False)
print(df.groupby(["system", "mark"]).size())
