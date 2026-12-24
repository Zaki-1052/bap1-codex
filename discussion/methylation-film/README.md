<!-- discussion/methylation-film/README.md -->
# Could MeCP2 reinforce the methylation phenotype after BAP1 loss?

[Presentation copy](BAP1-presentation.mp4) · [Full-quality master](BAP1-methylation.mp4) · [WT and KO side by side](../methylation-model/BAP1-WT-vs-KO.pdf) · [Figure guide](../methylation-model/README.md) · [Original discussion, verbatim](../methylation-film-discussion.md)

[![Proposed interaction between MeCP2, the NCoR complex and a histone tail](reader-frame.jpg)](BAP1-presentation.mp4)

**My bet is that methylated DNA could help maintain repression at a subset of sites that lose H3K27ac.** The strongest reason to show this in the film is the combination of CG and CAC changes at the same regulatory centers. Whether DNA modification initiated the acetylation loss is still open.

The starting point was [Zara’s conference model, slide 4](../URS-methylation.pdf#page=4). The film separates the two possible fates of a methylated site. MeCP2 can recognize 5mCG or mCAC, while TET can oxidize 5mC to 5hmC. The film also takes up two [questions from slide 11](../URS-methylation.pdf#page=11) about non-CG methylation and how to separate methylation from chromatin effects on probe binding.

The film runs for 2 min 22 s with on-screen text and no audio. The molecular scenes illustrate competing explanations. The bars and percentages report measurements from bulk mouse cerebellum enriched for granule nuclei. Molecular shapes, the relative positions of proteins, the number of bases shown reacting and the speed of each reaction are illustrative. These data cannot establish co-occupancy within individual cells.

## Where to pause at lab meeting

| Film time | What to look for | Evidence |
|---|---|---|
| 0:07–0:25 | BAP1 removes ubiquitin from H2A. In the KO the relative H2AK119ub signal shifts toward normally active elements. | [Lab context](../../astra-bap1/CONTEXT.md#bap1-and-polycomb-regulation) · [Normalization and timing](../../OPUS_REPORT.md) |
| 0:25–0:57 | The same proposed DNMT3A1 docking event plays out at two sites. In A, H3K4me3 and a bound factor could limit productive methylation. In B, loss of a factor could expose DNA. | [Domain recognition and substrate competition](../../reviews/synthesis_mechanism/evidence.md) · [Matched chromatin profiles](../../investigations/discordance/context.md) |
| 0:57–1:09 | WT and KO differ in opposite directions at the centers. Both groups have higher total modification in the outer 3–12.5 kb. | [Table, panel A](../../synthesis/data/position.tsv) · [Selection and weights](../../investigations/discordance/cores.md) |
| 1:09–1:29 | Follow the methyl substituent at carbon 5. Then switch populations to 5 kb intervals within highly acetylated genes. The adult excess emerges while both groups show a developmental decline in 5mCG. | [5mCG means and reaction steps](../5hmc-k27ac.md) · [Age and selection limits](../../investigations/gene_contacts/scale.md) |
| 1:29–1:39 | A recombinant probe binds DNA. Of 7,518 adult 401 bp windows with a GST gain and measurable CAC, 7,395 have a positive protected CAC difference. | [Counts, noncre / up / CAC, threshold 0](../../investigations/noncg/results/combined_prevalence.tsv) · [Probe specificity](../../investigations/noncg/records/literature.md) |
| 1:39–2:02 | The film now asks what endogenous MeCP2 might do. It recruits a corepressor complex containing HDAC3 in the model, and an acetyl group disappears. | [What the assay can measure](../../astra-bap1/CONTEXT.md#what-the-mecp2-experiment-measures) · [Why the distinction matters](../cac.md) |
| 2:02–2:22 | Reduced enhancer activity could lower transcription. Reduced transcription or altered factor occupancy could also favor deposition. The last frame asks how to distinguish feedback. | [Activity and chromatin](../../investigations/discordance/README.md) · [Competing mechanisms](../../reviews/synthesis_mechanism/README.md) |

## What convinces me, and where I hesitate

At the two selected classes of sites, the relative H2AK119ub change was matched by design. Both groups gain H3K27me3. What separates them most clearly is the local association between chromatin state and methylated DNA.

| Adult KO − WT | A · H3K4me3 and RING1B gain | B · H3K27ac loss |
|---|---:|---:|
| H2AK119ub, log₂ | +0.754 | +0.754 |
| H3K27ac, log₂ | +0.21 | −1.01 |
| 5mCG, percentage points | −5.26 | +8.75 |
| 5hmCG, percentage points | −2.24 | −1.46 |
| Protected CAC, percentage points | −0.95 | +4.27 |
| Total modified CG, percentage points | −7.52 | +7.29 |

The [DNA means](../../investigations/discordance/results/matched_summary.tsv) use `raw_U / windows / KR or Ac / core`. Chromatin values describe the [central kilobase](../../investigations/discordance/context.md). The 500 bp windows normally gain modified CG. Both KO groups have higher levels in the adult cohort than at P12. A shows a relative shortfall. B shows excess acquisition. The four pools of three animals per genotype are the biological measurements for adult evoC. Deep EM-seq uses the [same 24 animals](../../investigations/cohorts/README.md).

**Why include CAC?** The methyl-CpG binding domain of MeCP2 recognizes mCG and neuronal mCAC. At B centers, the two measurements move in the direction expected for additional binding opportunities. EM-seq combines methylated and hydroxymethylated CAC. The numerical association with the probe uses its own 401 bp population. We cannot transfer the 98.4% to the matched 500 bp centers or interpret it as a fraction of neurons. At sites selected for accessibility loss, the [probe response can be stronger on the flanks](../../investigations/noncg/README.md) than at the center.

**What does TET have to do with it?** DNMT3A deposits 5mC. Oxidation can change the availability of MeCP2 ligands, and 5hmC can persist or undergo further oxidation. A reduction in the first oxidation step alone would redistribute the two forms at fixed total if everything else stayed constant. It cannot by itself explain the +7.29 points of total modified CG in B. Additional methylation, less onward oxidation and removal, or different cellular contributions could change that total. The measurements do not tell us whether TET reached its capacity. [Adult Tet RNA](../../investigations/rna/REPORT.md) also gives little support to a general fall in Tet transcripts.

**Why feedback?** The model links a methylated site to the NCoR/SMRT corepressor complex through MeCP2. HDAC3 is part of that complex. A local drop in histone acetylation could reinforce reduced regulatory activity. The earlier discussion drew on [Clemens et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6980697/) for neuronal enhancer repression and [Boxer et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6982532/) for MeCP2–NCoR coupling and transcriptional initiation. Those studies motivate the proposal in this cerebellum. Our data do not establish loss of H3K27ac specifically through HDAC3 or repression of the gene nearest a given center.

The strongest alternative is that regulatory activity changes first. P12 already shows about a third of the adult acetylation loss at selected sites. P13 MeCP2-GST changes at adult probe gains are much smaller than in adults. Those are [different sites, assays and cohorts](../../OPUS_REPORT.md), so they cannot order events. H3K27ac loss was also a selection criterion in B. A correlation inside that class is insufficient to decide direction.

**The most informative observation would be selective recovery of H3K27ac and transcription while excess DNA modification persists.** Compare the Bap1 effect with and without an intact MeCP2–NCoR interaction, accounting for the reader perturbation's effect on its own. Check endogenous occupancy, acetylation and RNA at preselected sites in comparable cell states. Persistence of the acetylation deficit despite effective uncoupling would weaken the reader model. A full Dnmt3a deletion addresses writer dependence and changes the substrate for both MeCP2 and TET.

## How the film was made

The [camera and molecular movements](Choreography.hpp) and [on-screen text and plots](Shots.hpp) use a common timeline. The [geometry](Molecules.hpp) builds a right-handed double helix along a left-handed superhelix around an eight-part histone core. The [Metal shader](lighting.metal) calculates per-pixel sphere depth, directional lighting, contact shading, rim light and defocus. The [renderer](Render.hpp) draws text with Core Text and streams frames to FFmpeg. No structural coordinates or external imagery are used.

[Render commands and output](encode.log) · [Chapter times](chapters.ffmeta) · [Build command](Makefile) · [Main program](Film.mm)

The presentation copy and higher-bitrate master are both H.264, 1920 × 1080 at 24 frames/s. Both retain 14 chapters and all 3,408 frames. Git LFS stores the 108 MiB master. The 60 MiB presentation copy works with a regular Git checkout. If the master appears as a small text pointer, run `git lfs pull --include="discussion/methylation-film/BAP1-methylation.mp4"` from the repository root with Git LFS installed.

The original render used the Mac's M4 GPU, Xcode's C++ compiler, Metal, Core Text and FFmpeg with libx264. The Makefile clears inherited C header search paths for the compiler invocation because the shell's Command Line Tools include path took precedence over Xcode's C++ headers. The system configuration is unchanged.

To build a new copy on a Mac with Metal access and the same dependencies, run from this folder. Choose a fresh output name for any further render. The target refuses to overwrite an existing movie.

```sh
make render OUT=BAP1-replay.mp4
```

[Master verification](verification.log) · [Presentation encode and decoded frame count](presentation.log) · [First eight chapters](decoded-1.png) · [Last six chapters](decoded-2.png) · [Check of the deacetylation sequence](deacetylation-check.png)
