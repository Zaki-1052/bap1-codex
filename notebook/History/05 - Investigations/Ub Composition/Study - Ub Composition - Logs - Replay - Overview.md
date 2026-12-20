<!-- research/investigations/ub_composition/logs/replay/README.md -->
# In-place replay of the deterministic steps (12:59–13:02 UTC, December 19, 2026)

I re-ran the following scripts in place from the committed code and committed inputs:
- `summarize.py`, `crosstab.py`, `compartment_summary.py` and `compartment_matched.py`;
- `map_density_residual.py`, `map_pc1.py`, `map_rna_adjusted.py` and `map_intergenic_rna_own.py`;
- `me3_selection_check.py` and `hox_snr_check.py`;
- `../temporal_order/code/temporal.py` and `level_strata.py`.

All exited 0. The re-run left no committed result table changed (`git status` after the run). For the two gzipped tables in `temporal_order/results` only the gzip headers changed; the decompressed contents have identical MD5 to the committed versions. Logs of this replay are in this folder.

Not re-run in this replay: steps that recount fragments from parquets, which take minutes and are covered by the blind reimplementation in [../../verify/](../../verify/README.md); `verify_lab_scale.py`, already run twice; and the figure scripts, which embed PDF timestamps.

During the replay the other_assays agent re-pointed its adult H3K27me3 manifest to `work/retained/polycomb/fragments/`. I had moved its scratch copies to `work/retained/opus/fragments_me3_adult/`. The two sets of eight parquets are byte-identical (`cmp`). Its recount gave counts identical apart from the path column, and its derived tables (`mean_effects.tsv`, `unit_effects.tsv`, `key_numbers.tsv`) were unchanged.
