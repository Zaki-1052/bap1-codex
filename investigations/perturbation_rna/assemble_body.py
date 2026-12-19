#!/usr/bin/env python
# research/investigations/perturbation_rna/assemble_body.py
"""Assemble validated FANS body counts and the lab's reference-aligned intronic deciles."""
from pathlib import Path
import hashlib
import json
import os
import pandas as pd

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"
PARENT_SAF=Path(os.environ["WORK"])/"retained/long_genes/intron.saf"


def main():
    manifest=pd.read_table(OUT/"sample_manifest.tsv").query("assay == 'FANS'")
    body=[]
    deciles={}
    qc=[]
    body_features=None
    for row in manifest.itertuples(index=False):
        folder=OUT/"body_counts"/row.run_accession
        marker=folder/"complete.json"
        if not marker.is_file():
            continue
        data=json.loads(marker.read_text())
        for name,digest in data["count_sha256"].items():
            with (folder/name).open("rb") as handle:
                assert hashlib.file_digest(handle,"sha256").hexdigest()==digest
        qc.append(dict(run_accession=row.run_accession,condition=row.condition,rep=row.rep,
                       **data["assigned"],**data["validation"]))
        frame=pd.read_table(folder/"body.tsv",comment="#").set_index("Geneid")
        values=frame.iloc[:,-1].rename(row.run_accession)
        body.append(values)
        info=frame.iloc[:,:-1]
        if body_features is None:
            body_features=info
        else:
            assert info.equals(body_features)
        intron=pd.read_table(folder/"intron_deciles.tsv",index_col="GeneID")
        for field in intron.columns:
            deciles.setdefault(field,[]).append(intron[field].rename(row.run_accession))
    if not qc:
        raise RuntimeError("No completed body count libraries")
    body=pd.concat(body,axis=1)
    assert body.notna().all().all()
    body.rename_axis("gene_id").to_csv(OUT/"body_counts_body.tsv.gz",sep="\t")
    body_features.rename_axis("gene_id").to_csv(OUT/"body_features_body.tsv.gz",sep="\t")
    exact_deciles={}
    for key,items in deciles.items():
        matrix=pd.concat(items,axis=1)
        assert matrix.notna().all().all()
        matrix.rename_axis("GeneID").to_csv(OUT/f"reference_intronic_deciles_{key}.tsv.gz",sep="\t")
        exact_deciles[key]=matrix
    # Aggregate deciles of the independent parent's filtered long-gene intronic
    # annotation. These are a restricted set of unspliced reference bases, not
    # all introns in the genome.
    counts=exact_deciles["sense"]
    gene=counts.index.to_series().str.rsplit("_",n=1).str[0]
    intronic=counts.groupby(gene).sum()
    annotation=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv")
    gene_map=annotation.set_index("gene_id_unversioned").gene_id
    assert gene_map.index.is_unique
    assert intronic.index.isin(gene_map.index).all()
    intronic.index=intronic.index.map(gene_map)
    intronic.rename_axis("gene_id").to_csv(OUT/"body_counts_introns.tsv.gz",sep="\t")
    saf=pd.read_table(PARENT_SAF)
    saf["length"]=saf.End-saf.Start+1
    lengths=saf.groupby("GeneID").agg(length=("length","sum"),chrom=("Chr","first"),
                            strand=("Strand","first")).reset_index()
    lengths["gid"]=lengths.GeneID.str.rsplit("_",n=1).str[0]
    lengths["decile"]=lengths.GeneID.str.rsplit("_",n=1).str[1].astype(int)
    lengths.to_csv(OUT/"reference_intronic_decile_annotation.tsv.gz",sep="\t",index=False)
    pd.DataFrame(qc).to_csv(OUT/"body_count_qc.tsv",sep="\t",index=False)
    print("Completed FANS body/decile libraries",len(qc),"gene bodies",len(body),"intron genes",len(intronic))


if __name__=="__main__":
    main()
