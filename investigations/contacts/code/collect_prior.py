# investigations/contacts/code/collect_prior.py
"""Bundle the small prior laboratory comparisons and identify their scripts."""
from common import *
import shutil

def main():
    early=COOL/'exploratory/fig4_fixed_locus_and_buffering'
    methyl=MAR/'biomodal/downstream'
    tables=methyl/'plots/visualizations/tables'
    scripts=methyl/'scripts/viz_sections'
    previous=[
        tables/'90_pc1_regression_coefficients.tsv',tables/'90_variance_partition.tsv',
        tables/'91_shift_methylation_summary.tsv',tables/'91_stoichiometric_ratios.tsv',
        early/'results/age_geno_interaction.csv',early/'results/switch_heldout_recheck.csv']
    sources=[early/'scripts/age_genotype_interaction.py',early/'scripts/switch_heldout_recheck.py',
             early/'scripts/contact_compartment_score.py',early/'README.md',
             scripts/'section_90_5hmc_subcompartment_gradient_mechanism.R',
             scripts/'section_91_compartment_shift_stoichiometry.R']
    for p in previous: shutil.copy2(p,ROOT/'source'/p.name)
    file_index(sources+previous,'prior_files.tsv')
    print([p.name for p in previous])
if __name__=='__main__': main()
