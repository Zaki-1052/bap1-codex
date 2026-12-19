#!/usr/bin/env python
# research/investigations/perturbation_rna/eomes_core.py
"""Extract auditable core-library Eomes counts and fitted perturbation effects."""
from pathlib import Path
import pandas as pd
from sample_scores import library_inputs
from normal_scores import adult_salmon_libraries

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"


def main():
    annotation=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv")
    gene=annotation.loc[annotation.gene_symbol.eq("Eomes")]
    assert len(gene)==1
    identifier=gene.gene_id.item()
    gene.to_csv(OUT/"eomes_core_gene.tsv",sep="\t",index=False)
    manifest=pd.read_table(OUT/"sample_manifest.tsv")
    manifest=manifest.loc[manifest.assay.isin(["FANS","TRAP_KD"])].set_index("run_accession")
    assert len(manifest)==44
    membership=pd.read_table(OUT/"public_contrast_membership.tsv")
    primary=("etv1","top1_2b","brd4","slc8a1_all12")
    membership=membership.loc[membership.contrast.isin(primary)]
    labels=membership.assign(label=membership.contrast+"_"+membership.condition).groupby("run_accession").label.agg(";".join)
    qc=pd.read_table(OUT/"public_alignment_qc.tsv").set_index("run_accession")
    definitions={"core_primary_exon":"star_counts_primary.tsv.gz","STAR_unstranded":"star_counts_unstranded.tsv.gz",
                 "STAR_R1sense":"star_counts_R1sense.tsv.gz","STAR_R2sense":"star_counts_R2sense.tsv.gz",
                 "FANS_whole_body":"body_counts_body.tsv.gz","filtered_intronic":"body_counts_introns.tsv.gz"}
    records=[];availability=[]
    for label,filename in definitions.items():
        values=pd.read_table(OUT/filename,index_col="gene_id")
        assert values.index.is_unique
        if identifier not in values.index:
            availability.append(dict(measure=label,source=filename,n_samples=len(values.columns),Eomes_present=False))
            continue
        availability.append(dict(measure=label,source=filename,n_samples=len(values.columns),Eomes_present=True))
        for accession in values.columns:
            count=int(values.loc[identifier,accession]); total=int(values[accession].sum())
            sample=manifest.loc[accession]
            records.append(dict(measure=label,gene_id=identifier,run_accession=accession,assay=sample.assay,
                condition=sample.condition,rep=sample.rep,primary_membership=labels.get(accession,""),
                count=count,assigned_total=total,CPM=1e6*count/total,
                STAR_unique_mapping=qc.loc[accession,"Uniquely mapped reads %"],
                strand_ratio_R2_R1=qc.loc[accession,"strand_ratio_R2_to_R1"],
                source=f"{filename}"))
    out=pd.DataFrame(records)
    assert len(out.loc[out.measure.eq("core_primary_exon")])==44
    out.to_csv(OUT/"eomes_core_library_counts.tsv",sep="\t",index=False)
    pd.DataFrame(availability).to_csv(OUT/"eomes_core_availability.tsv",sep="\t",index=False)
    membership.to_csv(OUT/"eomes_core_membership.tsv",sep="\t",index=False)
    effects=[];fit_status=[]
    for measure,path in (("exon","public_de"),("body","public_de_body"),("filtered_intronic","public_de_introns")):
        for panel in ("etv1","top1_2b","brd4","slc8a1_all12","etv1_all12","top1_2b_all12",
                      "top1_2b_alt_fingerprint","top1_2b_metadata_last6","fans_top_ctrl_minus_etv1_ctrl"):
            file=OUT/path/f"{panel}_effects.tsv.gz"
            if not file.is_file():
                continue
            data=pd.read_table(file).loc[lambda x:x.gene_id.eq(identifier)]
            fit_status.append(dict(measure=measure,contrast=panel,source=str(file.relative_to(OUT)),Eomes_tested=not data.empty))
            if not data.empty:
                effects.append(data.assign(measure=measure,contrast=panel,source=str(file.relative_to(OUT))))
    results=pd.concat(effects,ignore_index=True)
    results.to_csv(OUT/"eomes_core_per_perturbation_effects.tsv",sep="\t",index=False)
    status=pd.DataFrame(fit_status)
    assert set(primary).issubset(set(status.loc[status.measure.eq("exon"),"contrast"]))
    status.to_csv(OUT/"eomes_core_fit_availability.tsv",sep="\t",index=False)
    gid=gene.gene_id_unversioned.item()
    lab_library=[]; lab_effect=[]
    for stage,name in [("adult","adult_te_age_sex_adjusted_genes.tsv"),
                       ("adult_salmon","salmon_adult_adjusted_genes.tsv"),
                       ("p12","salmon_p12_adjusted_genes.tsv")]:
        model=pd.read_table(RNA/name).query('gene_id_unversioned==@gid')
        assert len(model)==1
        lab_effect.append(model.assign(stage=stage,source=name))
        counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
        values=counts.loc[gid].rename("normalized_count").rename_axis("sample").reset_index()
        joined=meta.merge(values,on="sample",validate="one_to_one")
        lab_library.append(joined.assign(measurement_stage=stage))
    pd.concat(lab_effect,ignore_index=True).to_csv(OUT/"eomes_core_bap1_effects.tsv",sep="\t",index=False)
    pd.concat(lab_library,ignore_index=True).to_csv(OUT/"eomes_core_bap1_library_counts.tsv",sep="\t",index=False)
    print("Eomes model and library counts verified for",identifier,":",len(out),"library-feature rows")


if __name__=="__main__":
    main()
