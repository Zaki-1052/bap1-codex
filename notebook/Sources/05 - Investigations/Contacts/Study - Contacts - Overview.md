<!-- investigations/contacts/README.md -->
# Contacts, chromatin and the neuronal Bap1 response

**The amount and composition of CpG modification point to different parts of the phenotype.** H2AK119ub redistribution tracks the change in 5mCG + 5hmCG. Compartment movement tracks how much of this classified sum is 5hmCG. Much of the compartment signal is shared with changes in nuclear RNA. The two regional relationships remain after removing accessible sites and their flanks. The sum excludes modified calls whose type evoC could not resolve.

| Question | What I found | Evidence |
|---|---|---|
| Why can 5mCG change so little at a site gaining H2AK119ub? | The classified sum may rise mainly through 5hmCG. Matching RNA changes substantially reduces the composition difference between opposite PC1 shifts. | [Report](cg_response.md) · [CpG figure](figures/cg_axes.pdf) · [RNA controls](figures/rna_axes.pdf) |
| Where do several assays change together? | High H3K36me2 **level** and increased H2AK119ub identify 4,928 bins with strong regional changes. Matching four groups on other measurements weakens the case for a specific H3K36me2 interaction. | [Report](k36.md) · [Figure](figures/k36_context.pdf) |
| Do changes at distant contacts help? | At ≥2-fold early contact preference, the more contacted partner has the closer adult 5hmC-share response 57.2% of the time. Contact weights add little to gene-level RNA prediction after accounting for local activity and distance. | [Report](contacts.md) · [Figure](figures/physical_partners.pdf) |
| Is compartment maturation incomplete? | The mean genotype offset is already present early. A subset shows less decline and the rest shows more. At 93 directly linked gene starts with significant RNA declines during control development, 26 remain in A and seven of those have significantly higher adult mutant RNA. | [Report](development.md) · [Figure](figures/compartment_development.pdf) · [Locus atlas](results/switch_atlas.tsv) |

### Manuscript checks

The [subsequent review of 1C and 2E](../../reviews/audit_contacts/panels.md) supersedes the old overlap tests. [Native raw extraction and candidate selection](../../reviews/audit_contacts/loops/README.md) distinguish recovering the loop results numerically from assessing selection on the same maps. [Updated assessment of ABC](../../reviews/audit_contacts/abc.md).

- [Figure 4G and loop normalization](audit.md). The original staging reversed Figure 4G. The updated lab file corrects all 10,233 labels, and the [reconstruction](figures/panel_G_corrected.pdf) preserves the bin set. The newer 3 × 3 loop estimates reproduce using edgeR TMM.
- [ABC threshold artifact](abc.md). I recovered 14,457 omitted condition measurements on selected links. The effect on classification of individual links is substantial. [Utility](code/restore_pairs.py) · [Recovered values](results/abc_restored_pairs.tsv.gz)
- [Biomodal Section 41](k36.md). The six-mark logistic regression reproduces on 483 complete genes, all selected for a significant H3K36me2 peak. The pathway labels cannot measure enzyme-specific contributions. [Original and reproduced coefficients](results/legacy_6mark.tsv)

The reports separate genomic uncertainty, assay replication and mechanism. These are exploratory observational analyses on shared cohorts. [Predictions and decisions](plan.md) · [Methods](methods.md) · [Hi-C methods](hic_methods.md) · [Literature](reading.md) · [Checkpoint](checkpoint.md) · [Proposed central index entries](handoff.md)

## Updated laboratory files

During this study the lab updated the Hi-C panel staging and moved the 3 × 3 loops. [The source comparison](../../reviews/audit_contacts/live/verified.tsv) preserves both versions' hashes. The included results reflect the initial staging. [The tested patch](../../reviews/audit_contacts/replay.patch) is already applied to this code. New runs report the actual incoming labels and reject partially reversed exports. The revised default path is `hic/cool/diffhic/diffhic_troubleshoot` under LAB_RS. Set DIFFHIC_DATA for a different copy. On fresh workspaces regenerate the audit and map file inventories before calling verify. The original source paths in the retained inventories deliberately record the files at the time. [Frozen file hashes](../../reviews/final/contacts_original.sha256) · [Pilot rerun](../../reviews/audit_contacts/test_replay.log).

## Reproduction on EC2

Begin from a separate working copy of the downloaded research directory and the original input trees. [reproduce.sh](reproduce.sh) is a sequential replay of the successful stages. Each underlying analysis has been executed. The combined shell sequence was syntax-checked and its command list reviewed. It has not been executed as a new end-to-end run. It reuses the fixed result filenames and creates fresh logs. The script never calls the obsolete implementations archived in [code/history](code/history/).

1. Prepare the [shared measurements](../../code/core/README.md) through the WGBS stage. Keep the sample and chromatin catalogs with them. The parent precomputed 1 kb and 50 bp signals, cleaned genes, CpG dyads and counts are required in the named branches.
2. Prepare the [RNA results](../rna/REPORT.md), particularly the released workbooks, TE gene count reanalysis, age/sex adjusted tables, shared-release genotype-by-age model and sample correspondence. The [manifest](results/rna_bin_sources.tsv) identifies 14 original aligned RNA BAMs. The new public RNA re-quantification is not an input here.
3. Prepare the [non-CG study](../noncg/METHODS.md) through the per-chromosome pilot, deep gene counts, `pilot_genes.tsv.gz` and `combined_qc.tsv`. The current group-mean EM tracks are under `repos/new/noncg-combined`. Keep the [source files](results/deep_files.tsv) unchanged.
4. For relocation, set `ASTRA_ROOT`, `RESEARCH`, `REPOS`, `WORK`, `PY` and `MARINER` to the corresponding workspace root, research, synchronized repositories, writable working tree, Python executable and R prefix before sourcing [activate.sh](../../code/activate.sh). Also set `LAB_RS` to the tree corresponding to `/data2/rs_256`. Optional overrides are `RNA_BAM_DIR`, `REFFA`, `DIFFHIC_PREFIX`, `HICTK_PREFIX` and `CLEAVE_PREFIX`. Work outside shared input trees. The private environment is described in the [package inventory](../../environments/astra-initial.txt) and each [execution log](logs/).
5. Run from this directory with a new tag. Allow at least 15 GiB in the working tree for the contact products and temporary map copies, in addition to the original input trees and shared prerequisites. The script reads the original inputs without changing them.

```bash
# Preview the complete command list without executing an analysis.
SHOW_ONLY=1 bash reproduce.sh rerun

# Execute every stage. In a separate working copy, use this or selected sections below.
bash reproduce.sh rerun
```

For individual sections, use `bash reproduce.sh unique_tag section_name`. For single stages, use `bash run.sh stage_name unique_tag [arguments]`. In [run.sh](run.sh) the tag disambiguates the log, and logs contain exact arguments, code hashes, versions where printed and exit status. See [failed and resolved attempts](logs/environment_notes.md). The long ICE stage works only on disposable copies. The nonlinear RNA stage saves per-fold predictions with checksums on features, outcomes, partitions and hyperparameters. Run in an empty `work/retained/contacts` directory to recompute them.

| Section | Needs | Outputs and retained products |
|---|---|---|
| `audit` | Original lab files | Figure and methods checks, ABC restoration, annotations, prior work and source loop windows |
| `promoters` | audit, core genes | 5 kb maps, raw and normalized cis measurements, promoter models, orientation comparisons |
| `development` | audit, raw_maps from promoters, shared core tiles, RNA tables | PC1 tables, trans references and per-library scores, fixed-bin signals, gene trajectories |
| `genome` | development, shared CG and signal arrays, pilot non-CG and WGBS | 25 kb DNA and chromatin measurements, matching, masks, pilot checks, stage comparisons |
| `rna` | genome, RNA tables and BAMs | Assigned fragments, RNA predictors, precision checks and residual models |
| `joint` | rna, orientation stage, shared gene signals and EM group tracks | H3K36me2 interactions, alternate definitions, balancing and uncertainty |
| `partners` | joint and promoter contact stages | 25 kb contact diagonals, matched partner summaries, residual comparisons |
| `figures` | Completed result tables | Five report figures in PDF, SVG and PNG. Figure 4G renders in audit. |

The separate [retained inventory](results/retained.tsv) records locations relative to `work/retained/contacts` and regeneration stages. Original source paths, sizes and SHA256 values are recorded in [the input index](results/input_index.tsv), with links back to individual manifests. The [verification script](code/verify.py) performs scientific and structural checks on the current tables. Run it after a complete replay using `bash run.sh verify rerun`. [Verification log](logs/verify-delivery.log) · [Checksums of delivered files](SHA256SUMS)
