#!/usr/bin/env python
# research/investigations/rna/verify_final_outputs.py
"""Verify final RNA result population, direction, effect identity, and completeness."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("quant",type=Path)
a=p.parse_args();t=a.tables
meta=pd.read_table(t/"public_rnaseq_biology.tsv")
q=pd.read_table(t/"public_salmon_qc.tsv")
assert len(q)==24 and set(q.accession)==set(meta.accession)
assert (q.processed_pairs==q.archive_read_pairs).all()
assert q.library_types.eq("ISR").all()
assert q.n_transcripts.nunique()==1
for accession in q.accession:
    p=a.quant/accession
    assert (p/"quant.sf").is_file() and (p/"aux_info/meta_info.json").is_file()
annotation=pd.read_table(t/"gencode_vM10_genes_bed_coordinates.tsv")
assert len(annotation)==48440 and annotation.gene_id.is_unique
rows=[]
for stage,expected in (("p12",5),("adult",7)):
    m=meta[meta.stage==stage]
    assert (m.condition.value_counts()==expected).all()
    norm=pd.read_table(t/f"salmon_{stage}_unadjusted_normalized_counts.tsv").set_index("gene_id")
    assert set(norm.columns)==set(m.accession)
    raw=pd.read_table(t/f"salmon_{stage}_unadjusted_genes.tsv")
    adj=pd.read_table(t/f"salmon_{stage}_adjusted_genes.tsv")
    assert raw.gene_id.is_unique and adj.gene_id.is_unique
    assert set(raw.gene_id)==set(annotation.gene_id)==set(adj.gene_id)
    r=raw.set_index("gene_id").loc[norm.index]
    c=norm[m[m.condition=="ctrl"].accession].mean(axis=1)
    u=norm[m[m.condition=="mut"].accession].mean(axis=1)
    large=(r.log2FoldChange.abs()>=.25)&(r.baseMean>=10)&c.gt(0)&u.gt(0)
    sign_agreement=(np.sign(r.log2FoldChange[large])==np.sign((u-c)[large]))
    rows.append(dict(stage=stage,n_ctrl=expected,n_mut=expected,n_annotation_genes=len(raw),
                     n_modeled_genes=int(raw.in_model.sum()),n_large_reported=len(sign_agreement),
                     n_direction_agree=int(sign_agreement.sum()),
                     direction_fraction=float(sign_agreement.mean()),
                     n_unadjusted_bh_nonmissing=int(raw.padj.notna().sum()),
                     n_adjusted_bh_nonmissing=int(adj.padj.notna().sum())))
# Direct interaction coefficient must equal the two joint-stage contrasts'
# difference by construction, for both adjusted and unadjusted fits.
inter=[]
for model in ("unadjusted","adjusted"):
    d=pd.read_table(t/f"salmon_joint_{model}_genotype_age_interaction.tsv").set_index("gene_id")
    ad=pd.read_table(t/f"salmon_joint_{model}_adult_genotype.tsv").set_index("gene_id")
    e=pd.read_table(t/f"salmon_joint_{model}_early_genotype.tsv").set_index("gene_id")
    all=pd.concat([d.log2FoldChange,ad.log2FoldChange,e.log2FoldChange],axis=1).dropna()
    vals=all.iloc[:,0]-(all.iloc[:,1]-all.iloc[:,2])
    assert vals.abs().max()<1e-8
    inter.append(dict(model=model,n_genes=len(vals),max_abs_interaction_vs_contrast_difference=vals.abs().max()))
pd.DataFrame(rows).to_csv(t/"final_gene_model_verification.tsv",sep="	",index=False)
pd.DataFrame(inter).to_csv(t/"joint_interaction_verification.tsv",sep="	",index=False)
print(pd.DataFrame(rows).to_string(index=False))
print(pd.DataFrame(inter).to_string(index=False))
