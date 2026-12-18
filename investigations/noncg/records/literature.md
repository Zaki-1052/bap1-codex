<!-- investigations/noncg/records/literature.md -->
# What earlier work can and cannot explain

This investigation uses adult mouse cerebellar tissue. The GST-tagged MeCP2 CUT&RUN assay measures a supplied affinity reagent. Most mechanistic work below examines the endogenous protein, studies another part of the brain or tests a substrate in vitro. This limits inference about mechanism even where the measurements agree.

## Controls and assay chemistry

[Vaisvila et al., Genome Research (2021)](https://doi.org/10.1101/gr.266551.120) compared EM-seq and bisulfite measurements across several DNA inputs. In the NA12878 reference experiment (Figure 4 and Supplementary Figure 7), they used unmethylated λ and CpG-methylated pUC19. They found less than 0.6% residual λ methylation and about 96% pUC19 CpG methylation. The same pUC19 DNA gave less than 1.6% in CHG and CHH. Both chemistries count modified cytosines together, so I call the observed percentage at CAC a modified fraction. It does not directly distinguish 5mC from 5hmC. The lab's λ CH percentages exceed this reference study's values. A single correction for all molecules and contexts assumes transferability that the reference study does not establish.

The supplied laboratory EM pipeline documents the same control polarity in `repos/mariner_hi-c/biomodal/emseq/EM-seq/README.md`, under Reference Genomes. The evoC controls have the opposite polarity. Any extra DNA sequence identical to part of a control can distort a conversion estimate in either system. The effect on the inferred specificity depends on the source, depth and methylation of that extra DNA.

## Identity of the genetic driver

The supplied methylation draft identifies [JAX 011104](https://www.jax.org/strain/011104) at line 74. The [MGI allele record](https://www.informatics.jax.org/allele/MGI%3A3775845) describes Tg(Atoh1-cre)1Bfri. [Matei et al., Developmental Dynamics (2005)](https://doi.org/10.1002/dvdy.20551) describe the origin of the transgene in their experimental methods. Its design includes an Atoh1 regulatory fragment and P1 Cre. These sources do not establish the exact sequence at the pUC19 matches in these mice. Testing reads for matches to the Cre marker [X03453.1](https://www.ncbi.nlm.nih.gov/nuccore/X03453.1), the Atoh1 enhancer or the lab's mapped insertion neighborhood asks a different question from detecting genotype-linked pUC19-like DNA.

## Sequence and locus specificity

[Lagger et al., PLOS Genetics (2017)](https://doi.org/10.1371/journal.pgen.1006793) tested sequence specificity by competition, cell-based binding assays and brain chromatin profiling. Figure 1 tests binding to multiple sequence contexts. The methylated CAC motif competes strongly. The CAA and CAG contexts behave more like unmethylated controls, and the tested methylated CT motifs show little affinity. CAT differs across assays. Figure 2 reports binding to hydroxymethylated CAC in the cell assay. These comparisons motivate testing CAC, CTC, CAT, CAA and CAG separately. If CTC changes alongside CAC, that finding alone cannot show that the reagent recognizes CTC.

[Tillotson et al., Molecular Cell (2021)](https://doi.org/10.1016/j.molcel.2021.01.011) replaced the MeCP2 DNA-binding domain to preserve recognition of mCG while impairing non-CG binding. Mice with the domain swap developed severe neurological abnormalities. The authors also describe altered binding dynamics and a small increase in abundance of the engineered reader. This supports the biological relevance of non-CG recognition in mice, without establishing the affinity profile of the reagent in these data or a causal path to Bap1-mutant physiology.

[Stroud et al., Cell (2017)](https://doi.org/10.1016/j.cell.2017.09.047) mapped DNMT3A in early mouse brain, profiled methylation after deletion and tested effects of neuronal activity and altered transcription. Their data support the possibility that early transcription can shape adult gene-body mCA. A correlation between altered adult transcription and mCA by itself cannot determine which changed first.

[Clemens et al., Molecular Cell (2020)](https://doi.org/10.1016/j.molcel.2019.10.033) associated regional non-CG methylation with domain organization and tested enhancer responses in mouse cortex with altered MeCP2 dosage. This motivates comparing each peak with flanking sequence. Strong methylation changes extending outside peaks could arise in broad regulatory neighborhoods. A local maximum at GST peaks adds information about spatial scale but cannot reveal the order of molecular events.

## Scope

These targeted searches addressed EM-seq controls, the Math1-Cre driver, non-CG sequence specificity and regional methylation in neurons. Original papers and public records are linked where they inform an analysis. These notes do not establish priority for any particular discovery in the wider literature.
