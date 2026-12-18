#!/usr/bin/env python
# research/investigations/rna/developmental_alignment.py
"""Compare adult genotype effects with normal RNA development avoiding shared controls.

A naive correlation between adult-mutant/control and adult-control/early-control
effects is biased negatively by their shared adult control observations. Each
cross-fit uses disjoint adult control libraries and genotype comparisons matched
to the held-out controls by known adult age/sex/date strata. This estimates
association between relative RNA changes across genes; it does not estimate time.
"""
import argparse
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("--updated-symbols",action="store_true")
a=p.parse_args()
t=a.tables
meta=pd.read_table(t/"adult_workbook_te_library_matches.tsv")
# public labels with same final number match measured age, sex, birth and collection.
meta["pair_key"]=meta.public_name.str.extract(r"(\d+)$").astype(int)
ctrl_map=meta[meta.condition=="ctrl"].sort_values("pair_key")
mut_map=meta[meta.condition=="mut"].sort_values("pair_key")
assert len(ctrl_map)==len(mut_map)==7
assert ctrl_map.pair_key.to_list()==mut_map.pair_key.to_list()
for col in ["age_days","sex","birth_date","collection_date"]:
    assert ctrl_map[col].to_list()==mut_map[col].to_list()
annotation=pd.read_table(t/("workbook_gene_label_annotation_updated_symbols.tsv" if a.updated_symbols else "workbook_gene_label_annotation.tsv"))
if a.updated_symbols:annotation=annotation[annotation.vM10_gene_id.notna()]
else:annotation=annotation[annotation.vM10_n_matches.eq(1)]
# Unique autosomal genes only, avoiding sex chromosome confounding. Multiple
# original labels mapping to a single locus are excluded.
annotation=annotation[~annotation.vM10_gene_id.duplicated(keep=False)]
annotation=annotation[annotation.vM10_chrom.str.match(r"^chr[0-9]+$",na=False)]
annotation=annotation.set_index("original_workbook_label")
adult=pd.read_table(t/"adult_inferred_integer_counts.tsv").set_index("gene_symbol")
ctrl_cols=ctrl_map.workbook_sample.to_list()
mut_cols=mut_map.workbook_sample.to_list()
sources=[]
for label in ("p12_tads","p12_early_modality"):
    early=pd.read_table(t/f"{label}_inferred_integer_counts.tsv").set_index("gene_symbol")
    sf=pd.read_table(t/f"{label}_recovered_joint_library_factors.tsv").set_index("sample")
    # The joint estimate has adult_ prefixes for adult samples. Remove only
    # that prefix when selecting the matching adult count columns.
    adult_factors=sf.normalized_size_factor.rename(index=lambda x:x.removeprefix("adult_"))
    assert set(ctrl_cols+mut_cols).issubset(adult_factors.index)
    ycols=[x for x in early.columns if "ctrl" in x]
    assert len(ycols)==5
    genes=adult.index.intersection(early.index).intersection(annotation.index)
    ad=adult.loc[genes,ctrl_cols+mut_cols].div(adult_factors.loc[ctrl_cols+mut_cols],axis=1)
    y=early.loc[genes,ycols].div(sf.normalized_size_factor.loc[ycols],axis=1)
    ann=annotation.loc[genes]
    sources.append((label,ad.iloc[:,:7].to_numpy(),ad.iloc[:,7:].to_numpy(),y.to_numpy(),ann))
# If all-stage public Salmon fit is available, use gene-length and
# library-normalized counts computed in one joint model.
joint=t/"salmon_joint_unadjusted_normalized_counts.tsv"
if joint.exists():
    q=pd.read_table(joint).set_index("gene_id")
    ann=pd.read_table(t/"gencode_vM10_genes_bed_coordinates.tsv").set_index("gene_id")
    ann=ann[ann.chrom.str.match(r"^chr[0-9]+$",na=False)]
    genes=q.index.intersection(ann.index)
    q=q.loc[genes]
    biology=pd.read_table(t/"public_rnaseq_biology.tsv")
    young_ctrl=biology[(biology.stage=="p12")&(biology.condition=="ctrl")].accession.to_list()
    ac=q.loc[:,ctrl_map.accession].to_numpy()
    am=q.loc[:,mut_map.accession].to_numpy()
    yc=q.loc[:,young_ctrl].to_numpy()
    sources.append(("salmon_all",ac,am,yc,ann.loc[genes]))

all_stats=[]
all_genes=[]
bootstrap_rows=[]
for source,ac,am,yc,ann in sources:
    l_ac,l_am,l_yc=[np.log2(x+1) for x in (ac,am,yc)]
    for threshold in (10,50,100):
        eligible=((ac.mean(axis=1)>=threshold)&(yc.mean(axis=1)>=threshold)&
                  np.isfinite(ac).all(axis=1)&np.isfinite(am).all(axis=1)&np.isfinite(yc).all(axis=1))
        acx,amx,ycx=l_ac[eligible],l_am[eligible],l_yc[eligible]
        d_full=acx.mean(axis=1)-ycx.mean(axis=1)
        g_full=amx.mean(axis=1)-acx.mean(axis=1)
        def metrics(d,g,split):
            row=dict(source=source,min_control_mean=threshold,split=split,n_genes=len(d),
                     spearman=spearmanr(d,g).statistic,pearson=np.corrcoef(d,g)[0,1],
                     linear_slope=np.cov(d,g,ddof=1)[0,1]/np.var(d,ddof=1))
            for name,selected,direction in [("development_up",d>=.5,1),("development_down",d<=-.5,-1)]:
                vals=g[selected]*direction
                row[f"{name}_n"]=int(selected.sum())
                row[f"{name}_opposite_fraction"]=float(np.mean(vals<0))
                row[f"{name}_opposite_0.25_fraction"]=float(np.mean(vals<=-.25))
                row[f"{name}_median_signed_genotype_effect"]=float(np.median(vals))
            for gname,gsel,gsign in [("genotype_up",g>=.5,1),("genotype_down",g<=-.5,-1),
                                     ("genotype_small",np.abs(g)<.1,1)]:
                dd=d[gsel]
                row[f"{gname}_n"]=int(gsel.sum())
                if gname=="genotype_small":
                    row[f"{gname}_development_up_fraction"]=float(np.mean(dd>=.5))
                    row[f"{gname}_development_down_fraction"]=float(np.mean(dd<=-.5))
                else:
                    row[f"{gname}_strong_opposite_development_fraction"]=float(np.mean(dd*gsign<=-.5))
                    row[f"{gname}_strong_concordant_development_fraction"]=float(np.mean(dd*gsign>=.5))
            all_stats.append(row)
        metrics(d_full,g_full,"shared_all_controls")
        split_metrics=[]
        for dev_idx in combinations(range(7),3):
            geno_idx=list(set(range(7))-set(dev_idx))
            d=acx[:,dev_idx].mean(axis=1)-ycx.mean(axis=1)
            g=(amx[:,geno_idx]-acx[:,geno_idx]).mean(axis=1)
            metrics(d,g,"dev_ctrl_"+",".join(str(x+1) for x in dev_idx))
            if threshold==50:split_metrics.append((d,g))
        if threshold==50:
            # Spatial block resampling conditional on the measured animals.
            # Build split-specific sufficient statistics per 5-Mb block and
            # resample those blocks jointly across splits (no pseudo-replication).
            achrom="vM10_chrom" if "vM10_chrom" in ann.columns else "chrom"
            astart="vM10_start" if "vM10_start" in ann.columns else "start"
            eann=ann.iloc[np.flatnonzero(eligible)]
            block_labels=eann[achrom].astype(str)+":"+(eann[astart]//5_000_000).astype(str)
            codes,bnames=pd.factorize(block_labels)
            ns=len(bnames)
            n=np.bincount(codes,minlength=ns)
            sums=[]
            for d,g in split_metrics:
                sums.append(np.stack([np.bincount(codes,weights=z,minlength=ns) for z in (d,g,d*d,g*g,d*g)]))
            sums=np.array(sums)
            rng=np.random.default_rng(1167)
            for replicate in range(1000):
                w=np.bincount(rng.integers(0,ns,size=ns),minlength=ns)
                total=np.dot(n,w)
                sum_d,sum_g,ss_d,ss_g,ss_cross=(sums @ w).T
                cov=ss_cross/total-sum_d/total*sum_g/total
                var_d=ss_d/total-(sum_d/total)**2
                var_g=ss_g/total-(sum_g/total)**2
                bootstrap_rows.append(dict(source=source,replicate=replicate,n_blocks=ns,
                    mean_crossfit_pearson=np.mean(cov/np.sqrt(var_d*var_g)),
                    mean_crossfit_slope=np.mean(cov/var_d)))
            # Per-gene full estimates shown for downstream inspection; the
            # cross-fitted summary above addresses shared-control bias.
            gene_df=ann.iloc[np.flatnonzero(eligible)].rename_axis("source_gene_label").reset_index()
            gene_df["adult_vs_early_ctrl_log2_geomean"]=d_full
            gene_df["adult_mut_vs_ctrl_log2_geomean"]=g_full
            gene_df["source"]=source
            ds=np.stack([d for d,g in split_metrics])
            gs=np.stack([g for d,g in split_metrics])
            gene_df["crossfit_frac_genotype_up_development_down"]=( (gs>=.5)&(ds<=-.5) ).mean(axis=0)
            gene_df["crossfit_frac_genotype_down_development_up"]=( (gs<=-.5)&(ds>=.5) ).mean(axis=0)
            gene_df["crossfit_frac_genotype_up_development_up"]=( (gs>=.5)&(ds>=.5) ).mean(axis=0)
            gene_df["crossfit_frac_genotype_down_development_down"]=( (gs<=-.5)&(ds<=-.5) ).mean(axis=0)
            all_genes.append(gene_df)
suffix="_updated_symbols" if a.updated_symbols else ""
pd.DataFrame(all_stats).to_csv(t/f"rna_developmental_alignment_crossfit{suffix}.tsv",sep="\t",index=False)
pd.concat(all_genes,ignore_index=True).to_csv(t/f"rna_developmental_alignment_gene_effects{suffix}.tsv",sep="\t",index=False)
pd.DataFrame(bootstrap_rows).to_csv(t/f"rna_developmental_alignment_block_bootstrap{suffix}.tsv",sep="\t",index=False)
