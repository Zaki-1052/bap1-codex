#!/usr/bin/env python
# research/investigations/perturbation_rna/verify_crosswalk.py
"""Verify Zhao transcript identities with the paper's GENCODE M11 annotation.

Preserve all original mapping decisions and produce a verified and a strict
M10-concordant gene set. Long-list coordinates are independently checked.
"""
from pathlib import Path
import gzip
import hashlib
import os
import re
import numpy as np
import pandas as pd
from selected import direction_metrics, correlation_rows, bap1_inputs, AUTOSOMES

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"
ZHAO=HERE.parent/"nuclear/results"
M11=Path(os.environ["WORK"])/"downloads/perturbation_rna/gencode.vM11.annotation.gtf.gz"
EXPECTED_SHA256="745a97f681f10939db87f4eeb2460b04307fd34268652fff38414c299d8c8e54"


def read_m11():
    with M11.open("rb") as handle:
        assert hashlib.file_digest(handle,"sha256").hexdigest()==EXPECTED_SHA256
    tx=[]
    genes=[]
    pattern=re.compile(r'([a-z_]+) "([^"]+)"')
    with gzip.open(M11,"rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            cols=line.rstrip("\n").split("\t")
            if cols[2] not in ("gene","transcript"):
                continue
            attrs=dict(pattern.findall(cols[8]))
            row=dict(chrom=cols[0],start=int(cols[3])-1,end=int(cols[4]),
                     strand=cols[6],gid=attrs["gene_id"].split(".")[0],
                     name=attrs["gene_name"])
            if cols[2]=="transcript":
                row["tx"]=attrs["transcript_id"].split(".")[0]
                tx.append(row)
            else:
                genes.append(row)
    tx=pd.DataFrame(tx)
    genes=pd.DataFrame(genes)
    for name,table,identifier in [("tx",tx,"tx"),("gene",genes,"gid")]:
        dup=table.loc[table[identifier].duplicated(keep=False)]
        # GENCODE pseudoautosomal duplicates are explicitly excluded from this
        # stable-ID map; the principal expression analysis is autosomal.
        if not dup.empty:
            print(name,"duplicate IDs",dup.chrom.value_counts().to_dict(),flush=True)
            assert dup.chrom.isin(["chrX","chrY","X","Y"]).all()
    tx=tx.loc[~tx.tx.duplicated(keep=False)].copy()
    genes=genes.loc[~genes.gid.duplicated(keep=False)].copy()
    assert tx.tx.is_unique and genes.gid.is_unique
    if not tx.chrom.str.startswith("chr").all():
        tx["chrom"]="chr"+tx.chrom
        genes["chrom"]="chr"+genes.chrom
    return tx,genes


def overlap_fraction(chrom,start,end,other_chrom,other_start,other_end):
    if any(pd.isna(value) for value in (chrom,start,end,other_chrom,other_start,other_end)):
        return np.nan
    if chrom!=other_chrom:
        return 0.0
    return max(0,min(end,other_end)-max(start,other_start))/(end-start)


def mapping():
    base=pd.read_table(OUT/"published_transcript_mapping.tsv.gz").rename(
        columns={"gid":"original_gid","gene_symbol":"original_gene_symbol"})
    long=pd.read_table(ZHAO/"long_transcripts.tsv.gz").rename(columns={"group":"panel"})
    locus=long[["panel","source_row","tx","chrom","start","end"]].rename(
        columns={"chrom":"paper_chrom","start":"paper_start","end":"paper_end"})
    assert not locus.duplicated(["panel","source_row","tx"]).any()
    base=base.merge(locus,on=["panel","source_row","tx"],how="left",validate="many_to_one")
    m11,m11genes=read_m11()
    m11=m11.rename(columns={key:f"m11_{key}" for key in m11.columns if key!="tx"})
    base=base.merge(m11,on="tx",how="left",validate="many_to_one")
    annotation=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv")
    annotation=annotation.rename(columns={"gene_id_unversioned":"gid","gene_symbol":"symbol"})
    assert annotation.gid.is_unique
    # M11 source parent gene ID first, then inspect overlap against M10 gene.
    meta=annotation.set_index("gid")
    symbols=annotation.loc[~annotation.symbol.duplicated(keep=False)].set_index("symbol")
    results=[]
    for row in base.itertuples(index=False):
        d=row._asdict()
        d["paper_symbol_matches_M11"]=row.name==row.m11_name
        gene=None
        reason=None
        if pd.notna(row.m11_gid) and row.m11_gid in meta.index:
            gene=meta.loc[row.m11_gid]
            reason="M11_parent_gene_stable_ID"
        elif row.name in symbols.index and pd.notna(row.m11_chrom):
            candidate=symbols.loc[row.name]
            fraction=overlap_fraction(row.m11_chrom,row.m11_start,row.m11_end,
                                      candidate.chrom,candidate.start,candidate.end)
            if np.isfinite(fraction) and fraction>=.8:
                gene=candidate
                reason="unique_paper_symbol_and_M11_transcript_locus"
        elif row.name in symbols.index and pd.notna(row.paper_chrom):
            candidate=symbols.loc[row.name]
            fraction=overlap_fraction(row.paper_chrom,row.paper_start,row.paper_end,
                                      candidate.chrom,candidate.start,candidate.end)
            if np.isfinite(fraction) and fraction>=.8:
                gene=candidate
                reason="unique_paper_symbol_and_paper_locus"
        if gene is None:
            d.update(verified_gid=np.nan,verified_symbol=np.nan,verified_reason="unresolved",
                     m11_tx_in_verified_gene=np.nan,paper_interval_in_verified_gene=np.nan,
                     strict_concordant=False)
        else:
            gid=gene.name
            if reason.startswith("unique_"):
                gid=gene.gid
            m11_fraction=overlap_fraction(row.m11_chrom,row.m11_start,row.m11_end,
                                          gene.chrom,gene.start,gene.end)
            paper_fraction=overlap_fraction(row.paper_chrom,row.paper_start,row.paper_end,
                                            gene.chrom,gene.start,gene.end)
            # A stable parent ID and the correct chromosome provide strong identity
            # evidence, but appreciably changed transcript/gene extent is flagged.
            locus_compatible=(np.isnan(m11_fraction) or m11_fraction>=.8) and (
                np.isnan(paper_fraction) or paper_fraction>=.8)
            if not locus_compatible:
                d.update(verified_gid=np.nan,verified_symbol=np.nan,verified_reason="incongruent_locus",
                         m11_tx_in_verified_gene=m11_fraction,paper_interval_in_verified_gene=paper_fraction,
                         strict_concordant=False)
            else:
                strict=(gid==row.original_gid and row.name==row.original_gene_symbol and
                        bool(d["paper_symbol_matches_M11"]) and np.isfinite(m11_fraction))
                d.update(verified_gid=gid,verified_symbol=gene.symbol if reason=="M11_parent_gene_stable_ID" else row.name,
                         verified_reason=reason,m11_tx_in_verified_gene=m11_fraction,
                         paper_interval_in_verified_gene=paper_fraction,strict_concordant=strict)
        results.append(d)
    mapped=pd.DataFrame(results)
    mapped["changed_parent"]=(mapped.original_gid.fillna("missing")!=mapped.verified_gid.fillna("missing"))
    mapped.to_csv(OUT/"published_transcript_crosswalk.tsv.gz",sep="\t",index=False)
    mapped.loc[mapped.changed_parent|~mapped.strict_concordant].to_csv(
        OUT/"published_transcript_discrepancies.tsv",sep="\t",index=False)
    print(mapped.groupby("panel").agg(rows=("tx","size"),original_mapped=("original_gid","count"),
        verified_mapped=("verified_gid","count"),changed=("changed_parent","sum"),
        strict=("strict_concordant","sum")).to_string(),flush=True)
    return mapped


def gene_sets(mapped,strict):
    frame=mapped.loc[mapped.verified_gid.notna()]
    if strict:
        frame=frame.loc[frame.strict_concordant]
    rows=[]
    for (kind,panel,gid),g in frame.groupby(["panel_type","panel","verified_gid"]):
        directions=g.direction.unique()
        direction=directions[0] if len(directions)==1 else "conflict"
        effect=g.effect.dropna()
        rows.append(dict(panel_type=kind,panel=panel,gid=gid,direction=direction,n_transcripts=len(g),
          numeric_effect=len(effect),published_effect=effect.median() if len(effect) else np.nan,
          all_symbols=";".join(sorted(set(g.name.dropna())))))
    return pd.DataFrame(rows)


def run_sets(selected,suffix):
    selected.to_csv(OUT/f"published_gene_sets_{suffix}.tsv",sep="\t",index=False)
    effects=bap1_inputs()
    rows=[];correlations=[]
    for panel,genes in selected.groupby("panel"):
        for stage,g in effects.groupby("stage"):
            population=g.merge(genes,on="gid",how="left",validate="one_to_one")
            eligible=population.chrom.isin(AUTOSOMES)&population.bap1.notna()
            for threshold in (10,50):
                frame=population.loc[eligible&population.baseline.ge(threshold)]
                target=frame.loc[frame.direction.isin(["loss","gain"])]
                correlations.extend(correlation_rows(target,stage,panel,threshold))
                for direction in ("loss","gain"):
                    for long_genes in (False,True):
                        rows.extend(direction_metrics(frame,stage,panel,direction,threshold,long_genes))
    pd.DataFrame(rows).to_csv(OUT/f"selected_direction_metrics_{suffix}.tsv",sep="\t",index=False)
    pd.DataFrame(correlations).to_csv(OUT/f"selected_correlations_{suffix}.tsv",sep="\t",index=False)


def main():
    mapped=mapping()
    run_sets(gene_sets(mapped,False),"verified")
    run_sets(gene_sets(mapped,True),"strict")


if __name__=="__main__":
    main()
