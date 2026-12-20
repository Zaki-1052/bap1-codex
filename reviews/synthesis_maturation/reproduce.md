<!-- reviews/synthesis_maturation/reproduce.md -->
# Reproducing the reference comparison

[Scientific account](README.md) · [Definitions](methods.md) · [Pre-analysis decisions and later tests](decision.md) · [Inputs and retained products](results/manifest.tsv)

## On a laptop

From this directory inside the downloaded research folder, use NumPy and pandas, plus PyArrow for the second check.

~~~bash
python -B code/verify.py
python -B code/check_windows.py
~~~

The first script checks the plotted values and chromosome bootstrap, 5,220 assignment summaries and 190 conditional summaries from distributed tables. The second rebuilds all 528 group-by-sample means in the extended comparison using the per-window data. Neither repeats upstream sequence alignment or experimental labeling. [Verifier log](logs/verify.log) · [Window-level recovery](logs/windows.log) · [Isolated test](logs/local_check.log)

* [CG source profiles](results/cg_profiles.tsv) and [support](results/cg_support.tsv) derive from [individual means](results/cg_levels.tsv) and [chromosome sums](results/cg_sums.tsv.gz). The [per-assignment evidence](results/cg_assignments.tsv.gz) leads to [range bounds](results/cg_bounds.tsv). [Pool summaries](results/age_pools.tsv) and [direct age comparisons](results/interaction.tsv) use the same support.
* [CAC profiles](results/cac_profiles.tsv) and [support](results/cac_support.tsv) derive from [group means](results/cac_levels.tsv) and [chromosome sums](results/cac_sums.tsv.gz). [Assignments](results/cac_assignments.tsv.gz) · [Bounds](results/cac_bounds.tsv). The CAC mature reference is a new aggregation from the same nuclei as the adult CG reference.
* [Extended comparison with the four additional He mice](results/extended_levels.tsv) · [Chromosome sums](results/extended_sums.tsv.gz) · [Exposure and weight check](results/extended_ub.tsv) · [Common-site DNA](results/figure_windows.parquet) · [Applied weights](results/figure_weights.parquet) · [Held-out DNA columns](results/figure_ids.tsv). Join by `row` in the [Phase 2 panel](../../investigations/discordance/results/panel.parquet). In the `figure_windows` table, `T0` through `T15` are the percentages in [library order](../../investigations/acquisition/results/libraries.tsv). `n` counts joint dyads in the band, which can overlap those for other windows. The older mouse profiles correspond to [GEO sample IDs](../../investigations/acquisition/results/TAB_sources.tsv), WGBS only, a = replicate 1, b = replicate 2. In `extended_ub`, `attained` is the earlier full-window DNA result before filtering CpGs to common sites. The plotted values use the recomputed common positions in `figure_windows`.
* [Figure data](results/figure_values.tsv) · [Samples](results/figure_samples.tsv) · [Age-by-genotype estimates](results/extended_changes.tsv) · [Code](code/figure.py). The `KR` and `Ac` measures are absolute core percentages, `core` and `outer` are Ac minus KR, and `D` is core minus outer on that scale. The age reference range in [the table](results/extended_bounds.tsv) includes each He mouse separately.

## Rebuilding from the data on the server

Use a separate output copy, changing paths in the environment as in [the shared guide](../../REPRODUCE.md). The reproduction entry point runs inside the research workspace and requires the established input hierarchy. Each call to [run.sh](run.sh) writes a new log and will refuse an existing log name. The commands here use a prefix distinct from the originals. Use the printed prefix paths for matching private Python. The historical run used Python 3.12.16, NumPy 2.3.5, pandas 2.3.3, SciPy 1.18.1, h5py 3.15.1, PyArrow 20.0.0 and Matplotlib 3.11.2. No new packages or alignments are required.

Upstream requirements include the [original core grid](../../code/core/README.md), [16 integer count archives](../../investigations/counts/methods.md), [acquisition metadata](../../investigations/acquisition/reproduce.md), [mature reference nuclei](../../investigations/composition/methods.md), [He strand counts](../../investigations/direction/reproduce.md), [Laas mapped positions](../mixture_critique/reproduce.md), [raw H2AK119ub match](../../investigations/masking/ubiquitin.md), [Phase 2 windows and weights](../../investigations/discordance/code/panels.py) and [deep EM positions](../../investigations/discordance/code/extract_ch.py). The input lists include hashes for the [mature reference halves](results/mature_input.tsv), [individual nucleus records](../../investigations/composition/results/reference_provenance.tsv), [Laas mapping](../mixture_critique/results/mapped_files.tsv), [CG archives](../../investigations/acquisition/results/tiles.tsv), [He profiles](../../investigations/direction/results/files_WGBS.tsv) and [EM group tracks](../../investigations/discordance/results/em_counts.tsv).

~~~bash
cd /data2/codex/research/reviews/synthesis_maturation
bash run.sh repeat_cg code/cg.py
bash run.sh repeat_cac code/cac.py
bash run.sh repeat_cg_bounds code/compare.py cg
bash run.sh repeat_cac_bounds code/compare.py cac
bash run.sh repeat_age code/interaction.py
bash run.sh repeat_conditional code/conditional.py
bash run.sh repeat_pairs code/pairs.py
bash run.sh repeat_count code/independent.py
bash run.sh repeat_recount code/recount.py
bash run.sh repeat_figure code/figure.py
bash run.sh repeat_register code/register.py
bash run.sh repeat_export code/export.py
bash run.sh repeat_verify code/verify.py
bash run.sh repeat_check code/check_windows.py
~~~

The [regenerable intermediates](results/manifest.tsv) are under `work/retained/synthesis_maturation`, totaling about 126 MB. The CG and CAC parquet files store per-window profiles by coverage rule. The compressed CAC file holds position-level counts per mature class in the union of neighborhoods. The two verification tables preserve the independent slicing of CG profiles and weights. They can all be reconstructed. No unique measurements reside there.

## Checks and failed attempts

1. [First CG attempt](logs/cg.log) stopped on a grid mismatch before any biological comparison. The atlas uses 18,698,755 dyads with old rounded-track coverage. Updated counts leave 18,698,728. The [revised code](code/cg.py) checks both alignments explicitly before taking the common supported subset. [Old code](logs/cg_initial.py) · [Successful checks](logs/cg_aligned.log) · [Chromosome totals](results/covered_cg.tsv). Maximum discrepancy from the Phase 2 per-window profiles was below 0.000008 percentage point. The [CAC script](code/cac.py) restored both track means exactly. [Log](logs/cac.log) · [Site coverage](results/covered_cac.tsv) · [Nucleus counts](results/atlas_cac_counts.tsv).
2. [First summary](logs/compare_cg.log) failed on a pandas attribute name collision. [The next execution](logs/compare_cg_columns.log) found an empty bootstrap resample for the 12-class RING1B subset, with only four represented chromosomes in one group. I retained support and levels and omitted those bounds. The 12-class CAC grid admitted only a single window across all groups, so no 12-class CAC contrast is reported. [Initial script](logs/compare_cg_initial.py) · [Second script](logs/compare_cg_columns.py) · [Final script](code/compare.py) · [Completed CG comparison](logs/compare_cg_complete.log) · [CAC comparison](logs/compare_cac.log). All 18 tested unfiltered outcomes per context agree with the Phase 2 summaries.
3. [Age comparisons](logs/time_interaction.log), [conditional selection and alternate support](logs/credible.log) and [pair-specific direct tests](logs/pairs.log) are separate extensions. Their underlying [CG sums](results/cg_pairs_sums.tsv.gz), [CAC sums](results/cac_pairs_sums.tsv.gz), [conditional windows](results/conditional_windows.parquet) and [two-band support](results/two_band_levels.tsv) are retained.
4. A [second implementation](code/independent.py) directly sliced the dyad arrays for each window, restored assignments separately from the original reweighting file, and [recovered 960 means](logs/recount.log) to better than 0.000001 point. It adds He using the existing cross-assembly count grid. [Position checks](logs/independent.log) · [Age range calculation](code/recount.py) · [Exposure check](logs/register.log) · [Export](logs/export.log).
5. The [first figure](logs/plot.log) had the pre-He count maxima hardcoded in its note. The [revised figure](logs/plot_counts.log) derives them from the exact source table. See [initial code](logs/plot_initial.py) and [final code](code/figure.py). I inspected the revised rendering and source values. The [isolated copy](logs/local_check.log) verifies all displayed estimates from the local records.
