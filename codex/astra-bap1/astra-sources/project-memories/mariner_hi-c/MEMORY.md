# Mariner Hi-C Project Memory

## Feedback
- [No fallbacks in scientific code](feedback_no_fallbacks.md) — CRITICAL: never use fallback data, graceful degradation, or guessed values
- [User preferences](feedback_user_preferences.md) — No set -euo pipefail; review stats before committing to thresholds
- [File encoding gotchas](feedback_file_encoding.md) — Write tool produces CRLF on macOS; macOS awk lacks features
- [Never guess CLI commands](feedback_never_guess_commands.md) — CRITICAL: never fabricate flags; ask user to run --help first
- [Capture phase script output to phaseN.txt](feedback_phase_log_capture.md) — Always tee bash driver scripts to cluster/phaseN.txt; don't re-run scripts to chase stdout
- [Use sonnet for subagents](feedback_subagent_model.md) — Pass `model: "sonnet"` to Agent calls; haiku rejects the effort param under /effort max
- [Bivalent = repressed enhancer](feedback_bivalent_repressed.md) — PI says K4me1+K27me3 = Repressed_Enhancer, not Bivalent_Enhancer
- [File management philosophy](feedback_file_management.md) — All <100MB outputs + logs in repo; DATA_DIR only for large intermediates; must rsync cleanly
- [Plan lives in repo](feedback_plan_in_repo.md) — Always use repo PLAN.md, never .claude/plans/; user audits all markdown
- [No --vanilla, no SLURM installs](feedback_rscript_no_vanilla.md) — Never use Rscript --vanilla; never install packages inside SLURM jobs
- [Never run scripts yourself](feedback_never_run_scripts.md) — CRITICAL: give user the command to run; never execute R/Python/bash scripts via Bash tool
- [Combined outputs in subfolder](feedback_combined_output_subfolder.md) — Cross-TP outputs go in dedicated subfolder (e.g. combined/), not root output dir
- [HPC file transfer](feedback_hpc_file_transfer.md) — CRITICAL: never scp/rsync TO HPC; push to GitHub + pull on HPC; only rsync FROM HPC
- [Generous SLURM time](feedback_slurm_time_generous.md) — Never be conservative with --time; default 12h+ per job; user has large allocation
- [Don't argue requests](feedback_dont_argue_requests.md) — Just provide what's asked for; don't gatekeep files/commands
- [Dependencies always installed](feedback_dependencies_installed.md) — Never worry about package availability; user always has them
- [MeCP2 is CUT&RUN not ChIP](feedback_mecp2_cutnrun.md) — Use "signal" or "mark" in labels; never "ChIP"
- [No heredoc script creation](feedback_no_heredoc_scripts.md) — Never use cat<<EOF to create scripts; describe changes, let user edit
- [Explain script changes](feedback_explain_script_changes.md) — Always explain what/why in plain English; user must understand before running
- [Flag uncertainty](feedback_flag_uncertainty.md) — CRITICAL: never be confidently prescriptive about tools you don't understand; investigate first, prescribe second
- [Wait for subagents](feedback_wait_for_subagents.md) — CRITICAL: never draft plans before subagents return; reliability > speed
- [Annotate violin plots](feedback_violin_annotations.md) — Always show medians, Δ, p-values, and n= on violin plots; tails compress real differences
- [No fix narratives](feedback_no_fix_narratives.md) — Describe working methods as-is; never narrativize "was broken, now fixed"
- [No doomerism about incomplete arms](feedback_no_doomerism_incomplete_arms.md) — Routine pipeline reruns are not uncertain; don't fixate on pending samples
- [Grant voice primacy](feedback_grant_voice_primacy.md) — All prose must match the grant's own register; never write grant text directly

## Project
- [Run-5 is final](project_biomodal_run5_final.md) — Deep-seq 8 samples with sex covariate; update procedure in downstream/docs/UPDATE.md
- [Stripenn pipeline status](project_stripenn_pipeline.md) — ALL stages 0-7 complete; results docs updated with ChIP/enrichment/cross-timepoint
- [SNIPER/CALDER2 pipeline](project_sniper_calder2_pipeline.md) — SNIPER hg19-only; CALDER2 primary for mm10, SNIPER retrained as secondary
- [Master loop table](project_master_loop_table.md) — Sheet1 master_annotated_loops.tsv + Sheet2 anchor_span_signal.tsv; spine=7,981 FDR<0.05 (not the 2,910)
- [Biomodal canonical numbers](project_biomodal_canonical_numbers.md) — run-5 DMR counts 10,775/11,484, coordinated 78.7%; FIGURES.md/TODO.md/CLAUDE.md carry STALE numbers; source of truth = docs/PAPER_RESULTS_SYNTHESIS.md + docs/results/
- [Cre transgene blacklist](project_cre_transgene_blacklist.md) — Math1-cre inserts chr8:49.5Mb not chr6; 3 regions to mask from all results (26/165 early, 42/7981 late loops affected)
- [evoC non-CG is dead](project_evoc_noncg_dead.md) — evoC non-CG broken per Biomodal; EM-seq is sole non-CG platform

## Reference
- [External BigWig data](reference_external_bigwig_data.md) — methylation-tracks dir: mC/hmC per-sample + 7 histone/ATAC/MeCP2 marks
- [ChromHMM installation](reference_chromhmm_install.md) — v1.27 at cluster/ChromHMM/, wrapper on PATH via ~/.zshrc; 24GB Mac
- [HPC .hic file locations](reference_hic_files.md) — zalibhai/stripes/StripeCaller/data/hic/{250402,250831}/; ctea paths are outdated
- [multi_format_output formats](reference_multiformat_output_formats.md) — emits PDF+SVG+JPG only, NOT PNG; checked-in CLAUDE.md docs wrongly claim 4 formats
