#!/usr/bin/env python
# research/reviews/rna/recount.py
"""Reconstruct gene sums directly from Salmon records. Check sample influence."""
from hashlib import sha256
from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy.stats import t

HERE = Path(__file__).resolve().parent
TAB = HERE.parents[1] / "investigations/rna/tables"
QUANT = Path(os.environ["WORK"]) / "retained/rna/public_salmon"
CANDIDATES = ("Tet1", "Tet2", "Tet3", "Dnmt1", "Dnmt3a", "Dnmt3b", "Eomes", "Gclm",
              "Slc2a3", "Slc23a2", "Cxxc4", "Grin2c", "Etv1", "Brd4", "Top1", "Top2b")


def digest(path):
    result = sha256()
    with open(path, "rb") as src:
        for piece in iter(lambda: src.read(1024 * 1024), b""):
            result.update(piece)
    return result.hexdigest()


def recount():
    for manifest in ("core_input_checksums", "external_reference_checksums"):
        rows = pd.read_table(TAB / (manifest + ".tsv"))
        for item in rows.itertuples():
            assert Path(item.path).stat().st_size == item.bytes, item.input
            assert digest(item.path) == item.sha256, item.input
        print("confirmed", manifest, len(rows))
    runs = pd.read_table(TAB / "public_salmon_qc.tsv")
    mapping = pd.read_table(TAB / "gencode_vM10_transcript_gene.tsv").set_index("transcript_id")
    assert mapping.index.is_unique
    genes = pd.read_table(TAB / "salmon_all_estimated_gene_fragments.tsv").set_index("gene_id")
    assert genes.index.is_unique and set(genes.columns) == set(runs.accession) and len(runs) == 24
    for run in runs.itertuples():
        path = QUANT / run.accession / "quant.sf"
        assert digest(path) == run.quant_sf_sha256
        s = pd.read_table(path).set_index("Name")
        assert len(s) == run.n_transcripts and s.index.is_unique
        x = s.NumReads.groupby(mapping.loc[s.index, "gene_id"]).sum()
        assert set(x.index) == set(genes.index)
        error = (x - genes[run.accession]).abs().max()
        assert error < 1e-6
        print(run.public_name, run.accession, "max error", error)
    print("genes per accession",len(genes))


def fit(samples, response, stage):
    # Allow separate baselines for the two early days, with additive sex.
    # Later age+sex+date strata coincide with age alone, checked below.
    g = samples.condition.eq("mut").to_numpy()
    x = pd.get_dummies(samples.age_days).to_numpy(dtype=float)
    if stage == "p12":
        x = np.column_stack([x, samples.sex.eq("male")])
    else:
        assert len(samples[["age_days","sex","birth_date","collection_date"]].drop_duplicates()) == x.shape[1]
    x = np.column_stack([x,g])
    y = response.loc[samples.accession].to_numpy()
    assert np.linalg.matrix_rank(x) == x.shape[1]
    beta = np.linalg.lstsq(x,y,rcond=None)[0]
    df = len(y) - x.shape[1]
    se = np.sqrt(((y - x @ beta)**2).sum(axis=0)/df*np.linalg.inv(x.T @ x)[-1,-1])
    return beta[-1], t.ppf(.975,df)*se


def influence():
    meta = pd.read_table(TAB / "public_rnaseq_biology.tsv")
    rows = []
    for stage, n in [("adult", 7), ("p12", 5)]:
        m = meta.loc[meta.stage.eq(stage)]
        assert len(m) == 2*n and m.condition.eq("mut").sum() == n
        z = pd.read_table(TAB / f"salmon_{stage}_adjusted_genes.tsv")
        selected = z.loc[z.gene_symbol.isin(CANDIDATES)].set_index("gene_symbol").loc[list(CANDIDATES)]
        assert len(selected) == len(CANDIDATES)
        counts = pd.read_table(TAB / f"salmon_{stage}_adjusted_normalized_counts.tsv").set_index("gene_id")
        response = np.log2(.5+counts.loc[selected.gene_id]).T
        beta, hw = fit(m,response,stage)
        leave_one = np.stack([fit(m.drop(i),response,stage)[0] for i in m.index])
        for i, name in enumerate(CANDIDATES):
            d = selected.loc[name]
            rows.append([stage, name, d.log2FoldChange, d.lfcSE, d.padj, beta[i],
                         beta[i]-hw[i],beta[i]+hw[i],leave_one[:,i].min(),leave_one[:,i].max()])
    out = pd.DataFrame(rows, columns=["stage","gene","DESeq2_effect","DESeq2_SE","DESeq2_q",
                                        "OLS_effect","lo","hi","LOO_min","LOO_max"])
    out.to_csv(HERE/"influence.tsv",sep="\t",index=False)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    recount()
    influence()
