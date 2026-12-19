<!-- research/README.md -->
# BAP1 and maturation of the cerebellar genome

**Two types of region acquire nearly the same amount of modified CG during normal development. In adult Bap1 mutants they diverge.** After matching the control DNA at both ages, regions with higher H3K4me3 and RING1B have 8.76 percentage points less modified CG than controls. Regions with lower H3K27ac have 4.46 points more. Both groups have less 5hmCG. The opposite shifts in the total persist when the two groups have similar measured H2AK119ub gains.

**At individual CpGs, the two DNA strands reveal another part of the phenotype.** Sequence usually favors one strand more than the other in regions that normally gain modification. The adult mutant has a smaller difference between strands, even in one group where both strands gain modification on average. Two chemistries agree on its magnitude using DNA from the same 24 adult mice. They measure frequencies in the tissue and cannot pair cytosines on one molecule.

[Read the scientific report](FINDINGS.md) · [Review the corrections first](reviews/final/README.md) · [Check current work](STATUS.md)

## Figures to open first

| Figure | What to look for |
|---|---|
| [Matched regions](investigations/regulatory_dna/figures/matched.pdf) | Similar control levels at P12 and adult, the opposite adult effects and the many individual exceptions. [Within H2AK119ub gains](investigations/regulatory_dna/geography.md) |
| [Strand chemistry](investigations/evoc_strands/figures/chemistry.pdf) | Where the two strands separate in adults, and which chemical form changes. [EM-seq prediction](investigations/em_strands/README.md) · [Limits of the timing models](investigations/evoc_strands/timing.md) |
| [DNA and 3D maturation](investigations/architecture/figures/matched.pdf) | The normal broad contact transition largely proceeds while the DNA change is smaller. [Trans contacts](investigations/nuclear/trans.md) |
| [H3K27me3](investigations/polycomb/figures/joint.pdf) | Signal increases at many more active H2AK119ub gains than acquire a new peak. [Three marks and RNA loss](investigations/polycomb/residue.md) |
| [Intronic and spliced RNA](investigations/long_genes/figures/relative.pdf) | Much of the RNA loss at affected long genes occurs across the full gene. Its relationship with DNA composition varies with the RNA measurement. [External perturbations](investigations/perturbation_rna/CORE_BRD4.md) |

These are associations in bulk mouse cerebellar preparations enriched for granule nuclei. The controls and mutants are distinct cohorts at each age. Genes, sites and chromosome resamples do not increase the number of observed biological samples. The adult DNA results recur across four sex-by-batch comparisons. [Dropping one adult batch](reviews/integrated/assessment.md) preserves both findings. Cell composition is still relevant. The two groups describe a minority of sites, and accounting for additional chromatin changes reduces their separation. The measurements do not establish DNMT3A recruitment, TET activity or an ordered chain of events.

## Reviewing and rerunning the work

* [Denominators at H2AK119ub peaks](investigations/counts/README.md), [developmental differences](investigations/progression/README.md), [baseline chemistry at ATAC sites](investigations/dyads/README.md), [DNA mixture constraints](reviews/integrated/assessment.md), [other Dnmt3a models](investigations/cerebellar_dnmt/README.md) and [MeCP2-GST](investigations/noncg/README.md)
* [Cohorts and shared animals](investigations/cohorts/README.md), [nuclear RNA](investigations/rna/REPORT.md), [Hi-C](investigations/contacts/README.md), [H2A.Z](investigations/variant/README.md), [reference masking](investigations/masking/README.md) and [CG coverage gaps](investigations/evoc_support/README.md)
* [Hypotheses, negative results and changes of interpretation](memory/hypotheses.md), [research memory](memory/MEMORY.md), [independent reviews](memory/delegates.md), [literature](literature/README.md) and [scope at launch](setup/README.md)
* [Input inventory](manifests/inputs.tsv), [shared methods](code/core/README.md), [retained computational files](manifests/retained_files.tsv), [software](environments/) and [continuation](CONTINUATION.md)

The research directory contains the reports, figures, code and supporting estimates. Recomputing from the beginning needs the laboratory and public datasets listed in each study. No further file transfer is pending. The [final quality review](memory/closing.md) is in progress.
