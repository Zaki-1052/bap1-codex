#!/bin/bash
# research/reviews/opus_audit/docfix/verify/code/check_named_paths.sh
# Checks the backticked and command-line paths named in REPRODUCE.md (new and changed sections).
# Read only. Prints one line per path: OK / MISSING, with size or file count.
R=/data2/codex/research; W=/data2/codex/work; U=$R/investigations/ub_composition; FR=$R/reviews/opus_audit/fix_rerun
chk() { for p in "$@"; do if compgen -G "$p" >/dev/null; then for q in $(compgen -G "$p"); do printf 'OK\t%s\t%s\n' "$q" "$(du -sh "$q" 2>/dev/null | cut -f1)"; done; else printf 'MISSING\t%s\n' "$p"; fi; done; }
echo "## inputs list"
chk $W/retained/fragments $W/retained/opus/fragments $W/retained/opus/fragments_me3_adult \
    /data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi /data2/codex/repos/early-modality/data/PI/adult \
    /data/rs_256/genomewide_plots $W/retained/contacts/pc1_bins.parquet \
    /media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw /media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw \
    /media/rs_256/pearson_corr/IgG_aligned_reads_ctrl.bw \
    $R/reviews/opus_audit/code_delegates_1/verify/results/v7_density_unit_summary.tsv
echo "## step 3 and fix_rerun commands"
chk $R/code/opus/bam_fragments.py $FR/results/jobs_all.txt "$W/retained/opus/fragments/jobs*.txt" $FR/code/run_bam_fragments.sh \
    $FR/code/validate_fragments.py $FR/code/run_reruns.sh $FR/code/replay_other_assays.sh $FR/code/level_strata_devac_leak.py \
    $FR/code/compare_outputs.py $FR/verify/code/compare_reported.py $FR/logs/commands.log \
    $FR/results/md5_fullpair_fragments.txt $FR/results/md5_halfpair_superseded_fragments.txt $FR/results/fragments_validation.tsv \
    $W/scratch/opus_audit/code_main/fragments_fixed
echo "## superseded fragment folder"
chk $W/retained/opus/fragments_halfpair_superseded $W/retained/opus/fragments_halfpair_superseded/README.md
echo "  parquet counts: full $(ls $W/retained/opus/fragments/*.parquet | wc -l), half $(ls $W/retained/opus/fragments_halfpair_superseded/*.parquet | wc -l)"
echo "## estimator scripts and float32 tables"
chk $R/investigations/temporal_order/code/temporal.py $R/investigations/temporal_order/code/level_strata.py $U/code/p99_other_marks.py \
    "$U/results/superseded/p99_other_marks*.float32_swapped.tsv"
echo "## .halfpair superseded folders"
for d in $U/results/superseded $U/logs/superseded $U/figures/superseded $U/compartment/superseded $R/investigations/temporal_order/results/superseded $R/investigations/temporal_order/logs/superseded; do
  printf '%s\t%s\thalfpair files: %s\n' "$( [ -d $d ] && echo OK || echo MISSING)" "$d" "$(ls $d 2>/dev/null | grep -c '\.halfpair$')"; done
echo "## .preaudit files"
chk "$U/figures/superseded/*.preaudit" $U/results/superseded/figure_polycomb_data.tsv.preaudit $U/results/superseded/figure_panelD.tsv.preaudit \
    $U/logs/superseded/figure_main.log.preaudit $U/logs/superseded/figure_polycomb.log.preaudit
echo "## jobs_all.txt == jobs.txt + jobs2.txt (sorted)"
if diff <(sort $FR/results/jobs_all.txt) <(cat $W/retained/opus/fragments/jobs.txt $W/retained/opus/fragments/jobs2.txt | sort) >/dev/null; then echo "OK identical as sorted multisets ($(wc -l < $FR/results/jobs_all.txt) lines)"; else echo "DIFFER"; fi
