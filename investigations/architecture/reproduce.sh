# investigations/architecture/reproduce.sh
# From workspace root, use in a clean destination with prerequisites restored.
set -euo pipefail
source research/investigations/architecture/code/start.sh
for script in public granule; do
    bash "$A/code/$script.sh" > "$A/logs/$script.log" 2>&1
done
bash "$A/code/stage.sh" 'ingest public lab' 'profiles reference lab' maturation windows check_region 'omics summaries run examples' 'range_test lab' conditional matching regions retention timing epochs epoch_difference reselect switches plots
bash "$A/code/stage.sh" verify_range boundary local_boundary audit_s6 recover_s6 'local_boundary reassigned' boundary_checks audit_plot check_matrices 'external granule' 'external purkinje'
for script in stream chd4; do
    bash "$A/code/$script.sh" > "$A/logs/$script.log" 2>&1
done
bash "$A/code/stage.sh" 'profiles compare' comparator perturbations comparator_dna comparator_explain 'range_test external' same_measures joint partners_range reference_prediction separations range_plot deciles 'contact full' 'alternatives edges' 'finalize names manifest'
"$PY" -u "$A/code/finalize.py" verify > "$A/logs/verify.log" 2>&1
