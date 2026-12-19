# research/reviews/audit_methylation/source_manifest.py
"""Hash the precise lab and primary inputs consumed by this audit."""
import csv
import hashlib
import sys
import platform
import subprocess
import os
from pathlib import Path
import importlib.metadata as metadata

ROOT = Path(__file__).resolve().parents[3]
HERE=Path(__file__).resolve().parent
D=ROOT/'repos/mariner_hi-c/biomodal/downstream'
T=D/'plots/visualizations/tables'
S=D/'scripts/viz_sections'
primary=ROOT/'research/investigations'
inputs=[]
for n in [11,22,23,24,25,29,59,60,62,64,65,67,71,74,75,76,77,78,79,83,84,86,90,91,93]:
    paths=list(S.glob(f'section_{n:02d}_*.R'))
    if not paths:
        raise FileNotFoundError(n)
    inputs.extend(paths)
inputs += [
    S/'_shared_config.R',D/'scripts/preprocess_k119ub_bigwig.R',
    D/'data/k119ub_gene_signal.tsv',
    ROOT/'repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt',
    ROOT/'repos/mariner_hi-c/peaks/mecp2/MeCP2_up.bed',
    ROOT/'repos/mariner_hi-c/peaks/mecp2/MeCP2_down.bed',
    D/'peaks/MeCP2_ctrl_adultvsyoung_diffbind_results.txt',
    D/'peaks/MeCP2_mut_adultvsyoung_diffbind_results.txt',
    D/'modality/old/DMR_Genes_CG/DMR_mc_control__mutant_20260121_172049.bed',
    ROOT/'repos/early-modality/viz_sections/section_102_k119ub_peak_methylation.R',
    ROOT/'repos/emseq-repo/scripts/sections/60_mecp2/60_01_methylation_scale.R',
    ROOT/'repos/emseq-repo/scripts/sections/60_mecp2/60_02_k119ub_unmethylated.R',
    ROOT/'repos/emseq-repo/scripts/sections/60_mecp2/60_03_reconciliation.R',
    ROOT/'repos/emseq-repo/results/sections/60_mecp2/mecp2_signal_mass_balance.tsv',
    ROOT/'repos/emseq-repo/results/sections/60_mecp2/60_02_gene_universe.tsv',
    ROOT/'repos/emseq-repo/results/sections/60_mecp2/mecp2_no_meth_genes.tsv',
    ROOT/'repos/emseq-repo/results/sections/60_mecp2/60_02_fisher_summary.tsv',
    ROOT/'repos/emseq-repo/scripts/sections/_shared_config.R',
    primary/'spatial/legacy/adult_genes.tsv.gz',
    primary/'counts/results/genes_sex_batch_equivalence.tsv.gz',
    primary/'counts/results/genes_sex_batch_models.tsv.gz',
    primary/'noncg/results/GST401_inputs.parquet',
    ROOT/'work/retained/noncg/legacy/signals.parquet',
    D/'modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_mc_control__mutant_20260402_191818.bed',
    D/'modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_hmc_control__mutant_20260402_191818.bed',
    D/'modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/Extract_20260402_190326/Extract_mc_regional-frac_20260402_190326.tsv.gz',
    D/'modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/Extract_20260402_190326/Extract_hmc_regional-frac_20260402_190326.tsv.gz',
]
for name in ['mecp2_gene_level_correlation','mecp2_coordinated_genes','59_quadrant_master',
             '60_mecp2_status_stats','diffbind_gene_level_all_marks','mecp2_dmr_overlap_summary',
             '65_mecp2_bound_no_methylation_genes','65_fisher_context_dependence','67_statistics',
             '71_statistics','71_model_comparison','71_variance_partition',
             '74_pairwise_fisher','75_peak_annotation_distribution','77_aging_peak_summary',
             '77_aging_overlap','77_shared_peak_fold_comparison','84_aging_methylation_overlap',
             '90_per_gene_pc1_assignment','90_mediation_comparison','90_pc1_regression_coefficients',
             '91_per_gene_shift_stoichiometry','91_shift_methylation_summary',
             '91_stoichiometric_ratios','compartment_gene_assignment','72_neuronal_gene_set_go_derived',
             '78_stoichiometry_slopes','64_global_methylation_summary','64_statistics',
             '62_variance_partition','baseline_hmc_predictor_all_genes','baseline_hmc_model_comparison',
             'dnmt3a_feature_matrix','dnmt3a_exclusive_model_comparison','62_model_comparison_summary']:
    inputs.append(T/f'{name}.tsv')
for name in ['figure3_findings','figure4_findings','figure5_findings']:
    inputs.append(D/'docs/figures'/f'{name}.md')
inputs.extend(HERE.glob('*.py'));inputs.extend(HERE.glob('*.R'))
with open(HERE/'sources.tsv','w') as f:
    writer=csv.writer(f,delimiter='\t')
    writer.writerow(['source_relative_to_codex_root','bytes','sha256'])
    for path in sorted(set(inputs)):
        if not path.is_file():
            raise FileNotFoundError(path)
        with path.open('rb') as inp:
            digest=hashlib.file_digest(inp,'sha256').hexdigest()
        writer.writerow([path.relative_to(ROOT),path.stat().st_size,digest])
with open(HERE/'software.tsv','w') as f:
    writer=csv.writer(f,delimiter='\t')
    writer.writerow(['software','version'])
    writer.writerow(['Python',sys.version.split()[0]])
    writer.writerow(['platform',platform.platform()])
    for k in ['numpy','pandas','scipy','pyarrow','scikit-learn','statsmodels','matplotlib']:
        writer.writerow([k,metadata.version(k)])
    mariner=Path(os.environ.get('MARINER',ROOT/'work/environments/mariner_env'))
    r=subprocess.run([str(mariner/'bin/Rscript'),'--vanilla','-e','cat(R.version.string)'],check=True,capture_output=True,text=True)
    writer.writerow(['R',r.stdout.strip()])
print('Manifest files:',len(set(inputs)))
