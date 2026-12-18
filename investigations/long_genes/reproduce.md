<!-- investigations/long_genes/reproduce.md -->
# Reproducing the comparison

Run inside the workspace with the [common setup](../../code/core/README.md). The starting data are the [RNA reconstruction](../rna/REPORT.md), [published transcript lists](../nuclear/README.md), [aggregated normal expression and vM11 checks](../perturbation_rna/checkpoint.md), [Hi-C bin sums](../nuclear/reproduction.md) and core 1 kb genome tiles. Raw intronic counts use the same adult STAR BAMs as the targeted RNA analysis. The assigned 25 kb follow-up requires those individual contact files to be complete. Reruns of the 100 kb analyses are independent of 25 kb in the lab cohorts. Both require the four public 25 kb maps. All scripts source the shared paths via environment variables. Examples use the script itself. The [log helper](../../code/logrun.sh) captures each executed command with a fresh log label.

~~~bash
source research/code/activate.sh
g="$RESEARCH/investigations/long_genes"
mkdir -p "$WORK/retained/long_genes" "$WORK/scratch/long_genes" "$g/results"
export JOBLIB_MULTIPROCESSING=0
"$PY" "$g/regions_long.py" setup
"$PY" "$g/regions_long.py" lab
"$PY" "$g/regions_long.py" external
"$PY" "$g/contact_measure.py" public_unmasked
tag=lab100
"$PY" "$g/contact_measure.py" "$tag"
"$PY" "$g/evidence.py" "$tag"
"$PY" "$g/signatures.py" "$tag"
"$PY" "$g/balance_split.py" "$tag"
"$PY" "$g/forecast.py" "$tag" ridge mean control DESeq2 state independent expressed
"$PY" "$g/forecast.py" "$tag" trees mean
"$PY" "$g/introns.py" build
"$PY" "$g/introns.py" sense --threads 2
"$PY" "$g/introns.py" opposite --threads 2
"$PY" "$g/mellen_data.py"
"$PY" "$g/mellen_supplements.py"
"$PY" "$g/reference.py"
~~~

[Genes](../../logs/long_setup.log) · [Tiled chromatin](../../logs/long_signals.log) · [External signal](../../logs/long_external.log) · [Lab contact totals](../../logs/long_100.log) · [Public totals](../../logs/long_public.log) · [Gene effects](../../logs/long_evidence100.log) · [Contrasts](../../logs/long_signatures100.log) · [Held control splits](../../logs/split_external100.log) · [Linear](../../logs/long_forecast100.log) and [nonlinear](../../logs/long_trees100.log) models · [Intron masks](../../logs/introns_setup.log) · [Sense reads](../../logs/introns_sense.log) · [Opposite strand](../../logs/introns_opposite.log). The first two prediction jobs emitted a joblib warning that multiprocessing was unavailable. They were specified as single-worker jobs and completed serially.

[Reference archive](../../logs/long_reference_data.log) · [Supplement tables](../../logs/long_reference_sheets.log) · [First file suffix error](../../logs/long_reference_check.log) · [Diagnostic conflict with supplied gene lengths](../../logs/long_reference_suffix.log). Read the most recent [checkpoint](checkpoint.md) for which subsequent stages have finished and what analysis remains.

The [second diagnostic](../../logs/long_reference_length.log) shows the duplicate Pcdha11 mapping. The [completed reference check](../../logs/long_reference_unique.log) excludes both competing genes and records [665 RefSeq discrepancies](results/mellen_length_conflicts.tsv.gz) between the reported length and the endpoint difference. The latter rows were excluded before the substantial-overlap comparison. The BioStudies S2 table and joint GEO data agree on the methylation values for all 31,161 nonempty rows. The Excel extension warning is from read-only access with openpyxl. This analysis never writes the source workbook.
