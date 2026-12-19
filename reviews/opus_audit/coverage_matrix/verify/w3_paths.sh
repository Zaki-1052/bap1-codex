#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/verify/w3_paths.sh
# Checks that every file, folder and glob cited in the wave-3 unit specs exists (read only).
echo "[$(date -u '+%F %T') UTC] start"
chk() { local n=0; for p in $2; do [ -e "$p" ] && n=$((n+1)); done; echo "PATH	$1	$2	matches=$n"; }
D=/data2/rs_256/workdir/DPA; V=/data2/codex/repos/mariner_hi-c/biomodal/downstream/scripts/viz_sections; R=/data2/codex/research
chk W3-01 "$D/samplesheets/K119ubsamples_instance.csv $D/samplesheets/K27acsamples_instance.csv $D/samplesheets/K27me3samples_instance.csv /data2/codex/work/retained/fragments"
chk W3-02 "$D/diffbind.R $D/diffbind_summits_false.R $D/ap_ml_diffbind.R $D/original $D/fin_forfigures $D/samplesheets"
chk W3-02-svg "$D/fin_forfigures/*/*volcano_plot.svg $D/fin_forfigures/*/*MA_plot.svg $D/fin_forfigures/*/*PCA_plot.svg"
chk W3-03 "$D/MeCP2 $D/samplesheets/MeCP2_P12_DiffBind_260528.csv $D/samplesheets/MeCP2_DiffBind_P12and13_260608.csv $D/samplesheets/MeCP2_adult_Fall2025.csv"
chk W3-04 "$V/section_03_dmr_statistics.R $V/section_08_enrichment.R $V/section_85_qc_pca_sex.R /data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results /data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv $R/investigations/assay_model"
chk W3-05 "$V/section_05_coordinated_changes.R $V/section_07_effect_size.R $V/section_10_chromatin_state.R $V/section_68* $V/section_69* $V/section_70* $V/section_63_mecp2_master_heatmap.R $V/section_30_polycomb_target_enrichment.R $R/reviews/audit_methylation/correct_gene_handoff.R"
chk W3-06 "$D/in_K27ac/K27me3_inK27ac_Bap1_adult $D/in_K27ac/ATAC_inK27ac_Bap1 $D/in_K27me3/K27ac_inK27me3_Bap1_adult $D/in_K27me3/ATAC_inK27me3_Bap1 $D/diffbind_peaklist_summits_false.R"
chk W3-07 "/data/rs_256/workdir/integrated_atac.sh $D/samplesheets/ATAC_instance.csv $D/fin_forfigures/ATAC_adult_Bap1_all /data/rs_256/genomewide_plots/ATAC_up.bed /data/rs_256/genomewide_plots/ATAC_down.bed"
chk W3-07-table "/data2/codex/repos/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
chk W3-08 "/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt $D/MeCP2/260806_MeCP2_adult_filtered_final $D/MeCP2/MeCP2_ctrl_adultvsyoung $D/MeCP2/MeCP2_mut_adultvsyoung"
chk W3-09 "/data2/rs_256/workdir/integrated.sh /data2/rs_256/workdir/aligned.aug10/integrated.step2.sh"
chk W3-10 "$D/ap_ml_diffbind.R $D/ap_ml_diffbind_peaklist.R /data2/rs_256/workdir/Func_annotation*"
chk W3-11 "$R/investigations/nuclear/contact_effects.py $R/investigations/valleys"
chk W3-12 "$R/investigations/four_dna $R/investigations/inside_genes $R/investigations/perturbation_rna $R/investigations/local_rna $R/investigations/cerebellar_dnmt $R/investigations/nsd_check $R/investigations/asymmetry"
chk W3-13 "$R/investigations/development $R/investigations/lineage $R/investigations/specificity $R/investigations/nuclear/history*"
chk W3-14 "/data/rs_256/genomewide_plots/251230-Challana-EmissionState12*.bed /data/rs_256/genomewide_plots/251230-Challana-EmissionState2*.bed /data/rs_256/genomewide_plots/251230-Challana-EmissionState3*.bed"
chk W3-15 "/data2/rs_256/hic/cool/paper/METHODS_AUDIT_2026-12-19.md /data2/rs_256/hic/cool/paper/Figure3* /data2/rs_256/hic/cool/paper/Figure7* /data2/rs_256/hic/cool/paper/Supplementary/S3* /data2/rs_256/hic/cool/paper/Supplementary/S9*"
echo "LINES ap_ml_diffbind.R annotatePeak/ChIPseeker:"; grep -n "annotatePeak\|ChIPseeker\|select=" $D/ap_ml_diffbind.R $D/ap_ml_diffbind_peaklist.R | head
echo "LINES in_K27ac folder:"; ls $D/in_K27ac
echo "[$(date -u '+%F %T') UTC] done"
