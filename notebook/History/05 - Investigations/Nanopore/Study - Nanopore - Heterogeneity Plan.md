<!-- investigations/nanopore/heterogeneity_plan.md -->
# How broadly does the matched reversal occur?

01:39 UTC. [The reserved chromosome test](logs/check_match.log) supports an overall reversal among aligned preference classes. A small number of overrepresented motifs could produce the result. I have not inspected estimates for individual 8-mers.

Count the number of matched oriented 8-mers and the proportion of their matched weight with positive gain and negative loss differences, retaining the other directions separately. Report all supported motifs and the subset with at least 20 matched units per comparison. The subset can still be noisy. Repeat by excluding each complete reverse-complement class of immediate 4-mers. Retain the original thresholds and inspect the sensitivity to the alternative published human TET2 titration and DNMT3A ESC rescue profile. The latter comes from a cell-based methylation measurement, distinct from the enzyme preference experiment. Use the prespecified 8-mer and 10-point match in the other reference mouse on chromosomes 5–19. This is an exploratory check after the aggregate finding.

### Restriction discovered while checking the proposed alternate profile

01:39 UTC. I checked the [Gao et al. methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7335073/) before using the rescue profile. The eRRBS section states that the two strands were collapsed. Even if a table contains distinct entries for a word and its reverse complement, this does not establish that the entries measure the intended strand. I therefore omit this cell-based orientation predictor. The biochemical preferences remain eligible. Test the human TET2 first-step profile as planned and compare the separate mouse TET1 and TET2 profiles with their average.
