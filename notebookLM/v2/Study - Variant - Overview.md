# Study - Variant - Overview

<!-- investigations/variant/README.md -->
# Does a third group of libraries confirm the direction?

**Yes, in aggregate.** At 501–2,000 bp from an external regulatory center, a side selected for an increase in H2A.Z relative to the other side has a lower 5mCG response. This relationship holds after matching differences in the other measured chromatin changes. The effect is modest and the genomic side chosen by H2A.Z need not be the side that gains H2AK119ub.

This check has two purposes. I wanted to know whether variation between neighboring positions is detectable again in separate chromatin libraries, and whether the pattern depends on how fragments are counted. The [original analysis](../asymmetry/README.md) describes the regions, distance ranges and the contrast. At each site the higher-shift side is whichever arm has the greater mutant minus control change in the orienting mark. It can incur a smaller loss or a larger gain.

| Orienting measurement | Held-out log₂ shift | 5mCG effect, points | 5hmCG effect, points | Classified sum, points |
|---|---:|---:|---:|---:|
| [H2A.Z](results/z_held.tsv.gz) | +.073 | −.470 | −.049 | −.520 |
| [ATAC](results/atac_held.tsv.gz) | +.064 | −.226 | −.125 | −.351 |
| [H3K27ac](results/ac_held.tsv.gz) | +.066 | −.294 | −.037 | −.331 |
| [H2AK119ub](results/ub_held.tsv.gz) | +.084 | −.067 | +.161 | +.095 |

The table gives the mean of the estimates over six assignments to three roles and two DNA batches, after balancing the other chromatin changes. These are sensitivity checks, with repeated use of the same libraries. Each orienting assay selects the fifth of 177,983 eligible regions with the greatest absolute difference in that split, 35,597 sites, then reweights them. The selected populations, units, offsets and precisions differ. The table does not measure how much more biologically effective one protein is than another.

With H2A.Z the independently measured shift is +.047 to +.098 across rotations. Its associated 5mCG change is −.63 to −.30 points. With H2AK119ub the held-out value is +.073 to +.091. The corresponding 5hmCG difference is +.13 to +.19. The files contain the signal estimate, two within-batch control and mutant observations for DNA, effective sample sizes, overlap diagnostics, directional fractions and chromosome resampling ranges. Small aggregate differences are compatible with variable point estimates at individual sites.

## How independent are these checks?

1. In one part of the chromatin dataset I identified left versus right orientation and selected sites using only that assay. A second set of control libraries for that mark contributed to balance. The third supplied independent measurements of the same chromatin change. I tested agreement with the original orientation after weighting. The roles were rotated over all assignments. This is a stronger check than measuring orientation in controls that were also used for matching.
2. DNA baseline covariates came from one batch of the adult evoC controls. The genotype effect comes from **the other batch**. I used the same sequence, P12 and chromatin covariates as [the arm analysis](../asymmetry/balance.py), then considered a separate adjustment for changes in all other marks. For non-orienting marks I consistently used their first control split. Those materials can include animals shared between assays. No simultaneous single-molecule measurements are present.
3. The H2A.Z partitions are the three observed sequencing runs. H3K27ac uses sets 1, 2–3 and 4–5 and H2AK119ub uses 1–2, 3–4 and 5–6. These follow the registration in public library names. ATAC uses 1+4, 2+5 and 3+6 so each part includes a measurement from both collections. [The split by collection](../specificity/README.md) is the stronger check of inter-batch recurrence for accessibility. The withheld libraries never enter the corresponding orienting signal or that mark's matching covariates. Both sexes or homogeneous ages cannot be assumed within every split. This is a within-cohort analysis.
4. The H2A.Z and ATAC estimates use proper pairs, both reads MAPQ ≥30, repeated outer endpoints collapsed to one observation and the left of the two central bases for even lengths. Both arm counts are in fragments per kb per ten million eligible fragments with a one-unit offset on the genotype mean. These choices change the representation from relative BigWig signal. H2AK119ub and H3K27ac still use numbered tracks with offset 0.25 here. Separate public reprocessing of [H2AK119ub](../masking/ubiquitin.md) and [H3K27ac](../fragments/README.md) is now complete for the cited studies. Those raw checks address different quantities. All raw counts must be supported by both mates. Spot checks compared indexed interval sums to individual fragments in every library.
5. The first raw pilot used H2A.Z, band 2. I then ran bands 0, 2, 3, 4 and 5 for all four assays, omitting band 1 because it overlaps both adjacent bands. Each split has a baseline model and one adding the other responses. Only the H2AK119ub comparison for 12.5–50 kb with the latter adjustment failed the established support criteria. The missing outcomes for those rows are intentional.

## Identity and biological interpretation

The [source BAMs](results/bam_metadata.tsv) have matching autosome lengths and carry the name of the input in the Bowtie 2 program record. I compared 1 kb midpoint counts with the corresponding binned signal across all 34 adult H2A.Z-family libraries on two chromosomes. The [correlation check](results/bam_matches.tsv) matched all 34 to the correct numbered files on both chromosomes (r ≥0.969), and found that several sets were ordered differently across experiments.

In particular, control numbers 1–4 and mutant numbers 3–6 are in the same H2A.Zac run, while controls 5–6 and mutants 1–2 are from another. Splitting at sample 3 creates poor reproducibility. I changed those splits to use observed run identity. H2A.Zub has identical numbering by genotype and two runs. The H2A.Z split was already balanced. The [historical protocol note](https://ferguson-lab-hq.slack.com/archives/C0A96NS8EKY/p1771459661252529) raises uncertainty about how modified H2A.Z affects the H2A.Z reagent. [The lab has previously compared its level with 5mC](https://ferguson-lab-hq.slack.com/archives/C0A96NS8EKY/p1797460196966429) at CpG islands. The comparison here is a different question about positional changes near distal sites. These are separate affinity measurements. An observed change in one cannot be translated into a proportion of nucleosomes bearing the modification.

A causal effect of methylation on variant deposition is plausible. [Shih et al. (2026)](https://doi.org/10.7554/elife.109762) used Xenopus extracts and reconstituted substrates. Methylating DNA changed H2A.Z deposition in a SRCAP-dependent manner. Some structural effects differed across DNA sequences. [Tollenaere et al. (2026)](https://doi.org/10.1038/s41467-026-70087-x) found modest acute methylation changes after SRCAP loss and evidence that altered transcription-factor binding could precede some changes. Earlier [Arabidopsis genetics](https://doi.org/10.1038/nature07324) suggests antagonism in both directions. These systems cannot settle direction in differentiated mouse granule neurons. Here either DNA chemistry, transcription-factor activity, accessibility, nucleosome turnover or reagent recovery could contribute to the observed association.

## Reproducing

Run the [core](../../code/core/README.md) and [raw ATAC](../fragments/README.md) preparations, including the C++ paired-end reader. Set Z_BAM_DIR if the laboratory BAM root moves. The first two commands are prerequisites for the [updated arm analysis](../asymmetry/README.md). Run that analysis through `effects.py` before the final two commands here.

```bash
source research/code/activate.sh
v="$RESEARCH/investigations/variant"
"$PY" "$v/original.py" --metadata-only
"$PY" "$v/identity.py"
"$PY" "$v/original.py" --marks z zac zub
"$PY" "$v/arms.py"
"$PY" "$v/confirm.py" --mark z ub ac atac
```

[Identity log](../../logs/variant_identity.log) · [Input audit](../../logs/variant_inputs.log) · [First library](../../logs/variant_pilot.log) · [All 34 original alignments](../../logs/variant_original.log) · [H2A.Z](results/z_pairs.tsv) · [H2A.Zac](results/zac_pairs.tsv) · [H2A.Zub](results/zub_pairs.tsv) · [Arm file checks](results/arm_sources.tsv) · [Arm measurements](../../logs/variant_arms.log) · [First orientation check](../../logs/variant_held_trial.log) · [Complete orientation check](../../logs/variant_held.log). The scripts use only the nominally unmodified H2A.Z antibody in the raw positional check. Additional modified-variant reads are retained for sensitivity analyses.
