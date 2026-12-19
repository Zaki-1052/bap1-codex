<!-- research/reviews/opus_audit/norm_literature/verify/logs/commands.md -->
# Commands run by the norm_literature verifier (December 19, 2026, UTC)

Python: `/data2/codex/work/environments/astra/bin/python -I`. R: DiffBind 3.16.0 from the lab env `/home/ubuntu/miniconda3/envs/diffbind` via `conda run --prefix` (read-only use; `R_LIBS`, `R_LIBS_USER` cleared). Downloads went to `/data2/codex/work/scratch/opus_audit/norm_literature_verify/src/`. No web query contained an investigator name, lab name or institution; sources were fetched by PMCID, PMID or DOI.

| UTC | Command | Log |
|---|---|---|
| 20:05 | `fetch_pmc.py . Bonhoure2014:PMC4079971:10.1101/gr.168260.113:24709819 Parmar2025:… Patel2024:… Skene2017:… Fursova2021:… Kolovos2020:… Meers2019:… Lun2016:… Lovén2012:… Egan2016:…` (NCBI efetch db=pmc; Crossref /works/DOI; Europe PMC by PMID) | [fetch_pmc.log](fetch_pmc.log) |
| 20:06–20:07 | `grep_text.py <source>.xml <ctx> <regex…>` for each quoted claim | [grep_sources_1.log](grep_sources_1.log), [grep_sources_2.log](grep_sources_2.log), [grep_sources_3.log](grep_sources_3.log) |
| 20:07 | `grep -n` on installed `DiffBind/doc/DiffBind.Rnw` and `DESCRIPTION`; grep of lab DPA scripts in `/data2/rs_256/workdir/DPA/` and `repos/mariner_hi-c/lab/pipeline-scripts/DPA/` for `dba.normalize`, `spikein`, `dba.analyze` | [diffbind_checks.log](diffbind_checks.log) |
| 20:08 | `conda run --prefix …/envs/diffbind Rscript --vanilla code/diffbind_default.R` (formals of `dba.normalize`, `pv.normalize` default resolution, default `AnalysisMethod`) | [diffbind_default.log](diffbind_default.log) |
| 20:09 | `curl https://doi.org/<DOI>`; `curl https://api.biorxiv.org/details/biorxiv/<DOI>`; `curl <jatsxml>` for GNOMES v1, Ambani v1 and v2, BASIN v2 (BASIN v2 refused with HTTP 429) | [preprint_metadata.log](preprint_metadata.log) |
| 20:10–20:11 | `grep_text.py` on GNOMES_v1.xml, Ambani_v1.xml, Ambani_v2.xml; reference-list parse for GNOMES refs 11–12 | [grep_preprints.log](grep_preprints.log) |
| 20:11 | `curl` CST blog `https://blog.cellsignal.com/chromatin-spike-in-normalization`; ChIPseqSpikeInFree raw README; `fetch_pmc.py` for de Mello 2024, Jin 2020, Orlando 2014; Colando 2025, Hu 2015; Chen 2015, Skene 2018, Patel 2026; Europe PMC core abstract for Skene 2018 | [grep_sources_4.log](grep_sources_4.log), [fetch_pmc.log](fetch_pmc.log) |
| 20:12–20:16 | `OMP_NUM_THREADS=2 python -I code/background_bins.py --out results/background_bins.tsv` | [background_bins.log](background_bins.log) |
| 20:16 | `python -I code/recompute_numbers.py` | [recompute_numbers.log](recompute_numbers.log) |
| 20:17 | count of `../references.tsv` rows and tiers | [references_count.log](references_count.log) |
| 20:18 | `conda run … Rscript code/diffbind_default.R` (re-run with the default `dba()` config printed) | [diffbind_default.log](diffbind_default.log) |
| 20:23 | `curl` BASIN v1 JATS (succeeded); `grep_text.py BASIN_v1.xml`; abstract sentence check in the bioRxiv API record | [preprint_metadata.log](preprint_metadata.log), [grep_preprints.log](grep_preprints.log) |
| 20:24 | grep of sibling units `norm_compare`, `rederive_offsets_background`, `parmar_method`, `offset_marks` for background-bin offsets and "local maxima"; read `norm_compare/results/adult_offsets_wide.tsv` | [sibling_units_grep.log](sibling_units_grep.log) |
| 20:25 | `python -I code/recompute_numbers.py` (re-run with per-date block 3b) | [recompute_numbers.log](recompute_numbers.log) |

Advisor: the first call (about 20:11) returned a rate-limit error. The second call (about 20:22, after the first README draft) succeeded; its five requested changes were applied (see README, Method).
