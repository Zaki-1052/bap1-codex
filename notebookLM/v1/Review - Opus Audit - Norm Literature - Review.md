# Review - Opus Audit - Norm Literature - Review

Source file: research/reviews/opus_audit/norm_literature/review.md
# Normalizing CUT&RUN when the perturbation may change the global amount of a mark

Opus audit unit `norm_literature`, December 19, 2026 (19:29–20:05 UTC). This is a literature review written for the Ferguson Lab's adult Bap1 Math1-Cre cerebellum CUT&RUN data. It is one part of the normalization stretch goal adopted after Cole's notes ([pi_notes.md](../../../memory/pi_notes.md)). The empirical comparison of normalizations on these data belongs to the sibling unit `norm_compare`, and the IgG re-analysis to `igg_new`. I did not recompute anything here. Where I use numbers from these data, they come from the Opus record ([OPUS_REPORT.md](../../../OPUS_REPORT.md), [ub_composition](../../../investigations/ub_composition/README.md), [spike README](../../../investigations/ub_composition/spike/README.md)) and I say so.

Every citation was opened. [references.tsv](references.tsv) gives the access tier for each:
- **F**: full text retrieved and grepped.
- **W**: vendor web page or software README, retrieved with curl and grepped ([logs/web_sources_grep.log](logs/web_sources_grep.log)).
- **A**: abstract only.
- **V**: vendor PDF, text extracted and grepped.
- **L**: documentation of the installed package.

The grep output behind each quoted sentence is in [logs/](logs/).

## 1. The short answer

1. **Cole's premise is right, and the literature agrees with it.** DNA added at the end of a CUT&RUN reaction corrects only for purification, library preparation and sequencing. It cannot correct for nuclei lost before or during digestion.
   - A vendor scientist quoted on the CST blog (**W**): "yeast and E. coli DNA can't correct for differences in starting cell number or early handling steps".
   - Patel et al. (2024, **F**): Drosophila DNA or E. coli carry-over "are added to CUT&RUN as a means for normalization of library preparation", and this "does not account for variation from antibody efficiency".
   - Skene & Henikoff (2017, **F**) added "1 ng of Drosophila DNA … after the cleavage reaction". When they normalized to that spike, "the number of cleavage events is proportional to the starting cell number". An end-added spike therefore yields signal per reaction, which scales with the nuclei present.
2. **The conclusion drawn from that premise does not follow.** The fact that end-added DNA cannot correct for lysis does not validate percentile scaling. Every relative normalization removes the unknown number of surviving nuclei by assuming that something else is constant per nucleus:
   - library size assumes the total;
   - background bins assume unmarked chromatin;
   - TMM, MAnorm and the 99th-percentile method assume a set of peaks.

   The percentile method removes lysis and any real global change together, just as read depth does. It differs only in which per-nucleus quantity it declares fixed. For H2AK119ub that quantity is the height of the top 1% of local maxima. Gained peaks dominate that top percentile after Bap1 loss (Opus O1). Bonhoure et al. (2014, **F**) warned that quantile-type methods "may miss uniform genome-wide increases or decreases". Parmar et al. (2025, **F**) cite Bonhoure as the conceptual model for the lab's method.
3. **For H2AK119ub in these data, the data-driven alternatives are not neutral either.** In controls, 49% of H2AK119ub reads lie in unmarked chromatin, which covers 70% of readable territory (Opus O1). All of the following assume that this compartment carries a constant amount per nucleus:
   - background bins (csaw; DiffBind `background=TRUE`, 15 kb);
   - the CUT&RUN greenlist;
   - IgG-anchored scaling (BASIN);
   - ChIPseqSpikeInFree, whose logic depends on the balance between enriched and background reads.

   For this mark, that constancy is the hypothesis under test, not a safe reference. O5 reduced the domain question to the unknown ratio of background fractions, b_ctrl/b_mut. These methods set that ratio by assumption.
4. **The one recent CUT&RUN benchmark that favors library size and background normalization does not transfer to this case.** Ambani et al. (2026, preprint, **F**) tested CTCF, BRG1 and estrogen receptor, which are sparse transcription-factor targets. There, most reads are background by construction.
5. **No retrospective method can recover the per-nucleus scale from these libraries.** The defensible retrospective approach has three parts:
   - lead with scale-free contrasts within each library;
   - express every class-level claim as a function of the one unknown per-library factor, and give the value at which its sign flips;
   - obtain one orthogonal per-nucleus measurement of total H2AK119ub, such as a quantified immunoblot, mass spectrometry or nuclear flow cytometry.
   Section 5 gives the procedure.
6. **The lab's planned method has a published basis, but it needs two additions.** That plan is to quantify the DNA remaining at the end and calibrate the spike-in to it.
   - The basis is the input-ratio correction of calibrated ChIP: Hu et al. 2015 (**F**), Fursova et al. 2021 (**F**; matched inputs for ChIP, a genomic DNA aliquot for nuclear RNA-seq), Patel et al. 2024 and 2026 (**F**). I found no published application to CUT&RUN.
   - First addition: measure **total genomic DNA in the reaction** (beads plus supernatant), in a species-specific way, rather than the released fragments.
   - Second addition: include a control for capture and cleavage efficiency, because genomes counted at the end do not measure how efficiently each genome was cut.

   Section 6 gives the design.

## 2. A model that shows what each method assumes

For library *i* and genomic class *r*, the expected number of sequenced fragments is

  R<sub>ir</sub> = k<sub>i</sub> · G<sub>i</sub> · ( e<sub>i</sub> · m<sub>ir</sub> + β<sub>i</sub> · g<sub>r</sub> )

| Symbol | Meaning | What changes it in this lab |
|---|---|---|
| G<sub>i</sub> | genomes (nuclei) whose chromatin is in the tube during digestion | nuclei counted × fraction surviving. **Cole: neuronal nuclei lyse unevenly during the reaction.** Possibly genotype-linked |
| m<sub>ir</sub> | amount of the epitope per genome in class *r* | **the biological quantity of interest** |
| e<sub>i</sub> | fragments released per epitope molecule | antibody occupancy, pA/G-MNase tethering, digestion, release, nuclear integrity, chromatin compaction |
| β<sub>i</sub> g<sub>r</sub> | untargeted fragments per genome, with shape g<sub>r</sub> (sums to 1) and amount β<sub>i</sub> | free or untethered MNase cutting, accessibility. Shape near territory in the O5 IgG tracks |
| k<sub>i</sub> | fraction of released fragments that become reads | purification, library PCR, pooling, sequencing depth |

The quantity we want is m<sub>ir</sub>. Reads give only the product. Each normalization divides R<sub>ir</sub> by something. The question is which factors that divisor contains.

- **Read depth (CPM, DiffBind default full library size):** divides by k G (e M + β), where M = Σ<sub>r</sub> m<sub>r</sub>. G and k cancel. Any change in total per-genome signal-plus-background is removed along with them.
- **Any end-added DNA (yeast or E. coli DNA in the stop buffer; carry-over E. coli at a constant enzyme dose):** divides by k only. The result, G(e m + β g), is per reaction, not per genome. Lysis (G) remains.
- **Exogenous nuclei or nucleosomes before the antibody (ChIP-Rx-style, SNAP-CUTANA):** divide by k e<sup>spike</sup> × (spike amount). This corrects efficiency only to the extent that the spike's efficiency tracks the sample's. It still contains G unless the sample-to-spike genome ratio is measured in the same tube.
- **Measured genomes, the lab's plan:** supplies G. Combined with a spike that supplies k, it gives e m + β g per genome. It still needs e and β.
- **Orthogonal per-nucleus total** (mass spectrometry, quantitative western, flow cytometry): measures M per histone or per nucleus with no CUT&RUN factors at all, but without genomic resolution.

## 3. Table of methods

Retrospective column: whether the method can be applied to the existing adult libraries without new wet-lab work. "Assumed invariant per nucleus" is my reading of each method in the framework above. The sources column gives what the source states.

| Method | Assumed invariant per nucleus (between genotypes) | Needs | Retrospective on these data? | Known failure modes | Key sources (tier) |
|---|---|---|---|---|---|
| **Library size / CPM / RPGC** (DiffBind default: "library size normalization based on full library sizes") | Total reads per genome, e·M + β | Nothing | Yes. This is the Opus "depth/share" scale and the scale of the lab's DiffBind calls ([lab_trace §4](../../../investigations/ub_composition/lab_trace/README.md): the lab scripts never call `dba.normalize`) | A global change in M is removed, and unaffected regions acquire changes of opposite sign (Lovén 2012: "equalizing values that are actually different") | DiffBind 3.16.0 vignette (**L**); Ross-Innes 2012 (**F**, DiffBind origin); Lovén 2012 (**F**); Reske 2020 (**F**) |
| **TMM / RLE on reads in peaks** (edgeR, DESeq2, DiffBind `library=RiP`) | Most peaks unchanged; changes balanced | Peak set | Yes | Robinson & Oshlack: "assumption that the majority of them are not DE". DiffBind vignette: avoid RiP "unless there is a good prior reason to expect balanced changes in binding" | Robinson & Oshlack 2010 (**F**); DiffBind vignette (**L**); Colando 2025 (**F**) |
| **Background bins** (csaw 10 kb TMM; DiffBind `background=TRUE`, default 15,000 bp bins, RLE/TMM) | The typical large bin carries no systematic change: untargeted β constant, or e·m in bins constant | Whole-genome counts | Yes | csaw: "more appropriate when global changes in binding are expected". DiffBind justifies it because enrichment occupies 100–600 bp intervals. **For a mark with pervasive signal across unmarked chromatin (H2AK119ub: 49% of reads in 70% of territory), large bins contain the signal and the assumption becomes the hypothesis** | Lun & Smyth 2016 (**F**); DiffBind vignette (**L**); Reske 2020 (**F**); Ambani 2026 preprint (**F**) |
| **Percentile / quantile scaling** (lab's 99th percentile of 50 bp local maxima, Parmar 2025; GNOMES 2026 reimplements it; quantile normalization) | Height of the top 1% of local maxima (percentile), or the whole distribution (quantile) | Signal tracks | Already applied. All plotted tracks share one p99 per mark (Opus) | Quantile-type methods "may miss uniform genome-wide increases or decreases" (Bonhoure). Quantro: these methods assume global differences are technical. **When the top peaks themselves change, their change is transferred with opposite sign to every other class** (Opus O1: H2AK119ub −0.28, H3K27ac +0.16, H3K27me3 +0.24 relative to depth). GNOMES says it does not assume equal total occupancy, but it was illustrated on P12/P21 H3K27me3 and expression, with no known global-shift ground truth | Parmar 2025 (**F**); Bonhoure 2014 (**F**); Hicks & Irizarry 2015 (**F**); Roule & Akizu 2026 preprint (**F**) |
| **MAnorm / MAnorm2** | Common peaks have equal average binding: "should exhibit similar global binding intensities" | Peak calls per sample | Yes | Fails when common peaks change systematically. In Bap1 loss, control active elements gain H2AK119ub in proportion to their acetylation (Opus F2), so common peaks are not neutral | Shao 2012 (**F**); Tu 2021 (**F**) |
| **ChIP-Rx / exogenous chromatin or cells before IP** (Drosophila or human chromatin; mixed cells) | Epitope per spike genome; spike-to-sample ratio identical across samples, or **measured in input** | Spike material with a conserved epitope or a second antibody; input sequencing | No. No exogenous nuclei in these libraries (a fly single-locus contaminant appears only on one flowcell) | Patel 2024: "the ratio between the spike-in and the sample chromatin is identical between conditions" is assumed. Across surveyed datasets with inputs, the median spike/target ratio varied 1.4-fold, extreme 12.4-fold. Only 27 of 53 datasets had appropriate inputs. Dickson 2020: spike-ins can be saturated and give a "sensitivity issue" | Orlando 2014 (**A**); Egan 2016 (**F**); Bonhoure 2014 (**F**); Hu 2015 (**F**); Fursova 2021 (**F**); Patel 2024 (**F**); Patel 2026 (**F**); Guertin 2018 (**F**). Analysis tools: SpikChIP (Blanco 2021, **F**), PerCell (Tallan 2025, **F**), SpikeFlow (Bressan 2024, **F**) |
| **E. coli carry-over** (from pA/pAG-MNase) | Carry-over DNA per reaction constant (same enzyme batch and volume), **and** equal genomes per reaction | E. coli alignment | Only within collection date. E. coli varies about 170-fold between dates and comes from one pre-formed fragment pool (§4.4 on whether it is carry-over or a stop-buffer spike). Cole: "probably not spiked" | Meers 2019: E. coli tracks a yeast spike-in (R² 0.96–0.99) "using the same batch of pAG/MNase", so it calibrates per reaction. CST blog: carry-over "cannot correct for differences in cell input or early wash steps" and "varies from lot to lot". EpiCypher: pure enzyme preparations need a post hoc spike. Same-date duplicates in these data: SD 0.38 log2 | Meers 2019 (**F**); Kaya-Okur 2019 (**F**); EpiCypher TDS 18-1401 (**V**); CST blog (**W**); spike README |
| **Defined DNA spike in the stop buffer** (yeast, Drosophila or E. coli DNA) | Nothing per nucleus. Corrects k only | Spike DNA, alignment | No | Skene & Henikoff 2017: "1 ng of Drosophila DNA was added after the cleavage reaction"; spike-normalized cleavage events were "proportional to the starting cell number", so the result is per reaction. CST blog: these spikes "can't correct for differences in starting cell number or early handling steps" | Skene 2017 (**F**); CST datasheet 40366 (**V**); CST blog (**W**); EpiCypher TDS (**V**) |
| **Exogenous nuclei added at the start** (Drosophila nuclei kits) | Spike nuclei behave like sample nuclei through permeabilization, binding, digestion and lysis | Spike nuclei; ideally a measured spike-to-sample ratio | No | Neuronal nuclei that lyse unevenly need not lyse like fly nuclei. CST keeps the spike/sample ratio "as consistent as possible" rather than measuring it | CST blog (**W**); Ambani 2026 (**F**: 20,000 S2 cells per reaction) |
| **SNAP-CUTANA barcoded designer nucleosomes** (EpiCypher K-MetStat: 16 nucleosomes, 15 methyl-lysine states plus unmodified) | Fixed number of modified nucleosomes per reaction; panel added "just before addition of primary antibody", scaled to cell number | Panel for the mark | No for H2AK119ub. The user guide (V1.2) lists methyl-lysine, HA and FLAG panels; a text search for "ubiq" and "H2AK119" found no match. Parmar 2025 used K-MetStat in cerebellar nuclei for antibody specificity | Guide 6.5 shows H3K27me3 normalization after tazemetostat (scale factor = % sample reads / % spike reads). The bead-bound nucleosomes do not share nuclear lysis or compaction, so they correct e and k but not G | SNAP-CUTANA guide (**V**); EpiCypher support page (**W**); Grzybowski 2015 (**F**); Shah 2018 (**F**) |
| **ICeChIP** (semisynthetic nucleosome ladder plus input) | None for the mark. Gives histone modification density, "the actual percentage of a mark's epitope present", per locus | Input sequencing, nucleosome standards | No (ChIP method) | Requires the IP to be linear. Per-nucleosome density is independent of how many nuclei survived, the property this lab needs | Grzybowski 2015 (**F**) |
| **siQ-ChIP** | None. Absolute scale from measured masses and volumes | Equal volumes, chromatin concentration and antibody load; input; measured IP and input DNA mass | No. Built on equilibrium capture in ChIP. I found no application to CUT&RUN (Europe PMC search) | Assumes antibody "not biased by genomic location". Requires sensitivity checks | Dickson 2020 (**F**); Dickson 2023 (**F**) |
| **Spike-in-free global-change inference** (ChIPseqSpikeInFree) | Uses the slope of the cumulative distribution of reads in 1 kb bins. Assumes enriched regions persist and their read share falls as the total rises | BAMs of one antibody | Possible | README: do not run it "without any biological evidences like Western Blotting". Broad marks need custom settings. **My inference: it reads a global change from the enriched/background balance, so it shares the background-invariance assumption** | Jin 2020 (**A**); GitHub README (**W**) |
| **Greenlist** (regions of constant noise in IgG/no-antibody CUT&RUN; mouse list provided) | Untargeted reads per genome in greenlist regions | Counts in greenlist | Possible, if the regions survive the lab's hard mask | Built from IgG constancy. Biased toward centromeres. Same β-invariance assumption. A related tool, Ryder, uses invariant internal reference regions such as CTCF sites, and rests on the same kind of invariance | de Mello 2024 (**F**); Nordin 2023 (**F**, mm10 CUT&RUN suspect list of recurrent negative-control peaks); Cao 2026 (**A**, Ryder) |
| **BASIN** (IgG "read sinks" as internal reference, with the CODA assumption check) | Untargeted reads at anchor regions | IgG libraries to define anchors; panel provided only for Drosophila dm6 | Possible, using the lab's IgG controls to build a mouse panel (OVERTURE) | Anchor representation "rises as specific signal falls". Validated on Drosophila Set2 H3K36me3 loss and a >100-fold input titration. It must be checked that anchors carry no H2AK119ub | Salzler 2026 preprint (**F**) |
| **Input/IgG-ratio scaling for peak calling** (SES, NCIS) | Background regions equal between ChIP and control | Control library | Not a between-genotype method | Scales ChIP against its own control, not across conditions. For Tn5 assays, Liu et al. argue that background normalization can distort signal-to-noise | Diaz 2012 (**F**); Liang & Keleş 2012 (**F**); Liu 2021 preprint (**A**) |
| **Parallel factor** (second antibody to an invariant target in the same sample) | Reference epitope per nucleus | Second IP, or pooled IP in ChIP | No | Guertin: "controls for cell lysis conditions, immunoprecipitation efficiency". In CUT&RUN the two antibodies cannot share a tube without barcoding, so the reference must be a separate tube from the same nuclei suspension | Guertin 2018 (**F**); DiffBind vignette (**L**) |
| **Multiplexed pooled IP** (MINUTE-ChIP) | None per sample. Samples are barcoded before one pooled IP; scaled by input | Barcoding of native chromatin | No (ChIP) | Removes IP-efficiency differences between samples. Not available for CUT&RUN | Kumar & Elsässer 2019 (**F**) |
| **Measured genomes in the tube** (the lab's planned method) | None for G. Still needs e and β | Species-specific quantification of total genomic DNA per reaction | No (not recorded). Check notebooks for post-digestion counts | Released fragments are not genomes. Fluorometry counts spike DNA too. Lysis before digestion versus after release changes what "remaining" means (§6) | Logic from Hu 2015, Fursova 2021, Patel 2024/2026 (**F**) |
| **Orthogonal per-nucleus totals:** quantitative western, histone mass spectrometry, nuclear flow or mass cytometry | Total histone (H2A or H3) as the denominator | Nuclei or histone extracts | Partly. The lab has a blot (manuscript Fig. S1C) that Opus described as unquantified. Stored nuclei or lysates would allow more | Western: linear range and normalization to total protein or total histone (Taylor & Posch 2014). Mass spectrometry: Kolovos 2020 measured about threefold more H2AK119ub1 in Bap1−/− ESCs by ArgC digestion. EpiTOF normalizes marks to total H3 and H4 per cell | Taylor & Posch 2014 (**F**); Sidoli 2016 (**F**); Kolovos 2020 (**F**); Cheung 2018 (**F**) |

## 4. Points that bear directly on these data

**4.1 What "the lab scale" asserts.** On the depth scale, every class share is relative to the library total. Every normalization is equivalent to choosing, for each library, one number: x<sub>i</sub>, the log2 ratio of total reads per genome, mutant over control. The lab's percentile scale corresponds to x = −0.28 for H2AK119ub (Opus O1, three recomputations). In other words, it asserts that mutant nuclei carry about 18% less total H2AK119ub signal-plus-background per genome than controls. Read depth asserts x = 0. Within-date E. coli asserts x ≈ +0.225 (95% CI −0.08 to +0.53), and only if E. coli per reaction and genomes per reaction are both equal. Lysis violates the second condition. The red-team review found the E. coli estimate about +0.50 above the lab scale. None of these is a measurement of x.

**4.2 Why background methods are not neutral for H2AK119ub.** The DiffBind vignette justifies background bins because enrichment is "expected to occur over relatively narrow intervals (roughly between 100bp and 600bp)". ESC work with calibrated spike-ins reports BAP1 loss raising H2AK119ub1 "largely uniform throughout the genome" (Fursova 2021, **F**), by about 1.5- to 2-fold (Fursova) or about threefold by mass spectrometry (Kolovos 2020, **F**). If anything similar happens in neurons, unmarked chromatin is where the change is, and a background-bin scale would remove it. The same applies to the greenlist, BASIN anchors and ChIPseqSpikeInFree. O5 expressed the domain question as −0.17 + log2(b_ctrl/b_mut). These methods fix that ratio at a value they do not measure.

**4.3 The Ambani 2026 benchmark.** There are two bioRxiv versions; I read both full texts.
- v1 says "library size or (ii) background to be the most robust" and "spike-in normalisation to be the least reliable".
- v2 matches the Europe PMC abstract: "data-driven normalisation approaches as implemented in DiffBind are the most robust". It says spike-ins have "variable performance across experiments" and that their use "should be justified with orthogonal assays".

Its global-shift tests (E2 versus no E2; sgER) concern a transcription factor. In that setting nearly all reads are background, so depth and background scaling approximate a constant per-reaction background. That is the condition that fails for a pervasive histone mark. Its spike-in finding nonetheless supports Cole's distrust of uncalibrated spike-ins: the experiment added 20,000 S2 cells per reaction with no measured spike-to-sample ratio.

**4.4 E. coli in these libraries.** Meers et al. (2019) show that E. coli carry-over calibrates samples "in a series" from "the same batch of pAG/MNase". Their figure varies cell number over several orders of magnitude, so the calibration is per reaction.

In the lab's libraries, the [spike README](../../../investigations/ub_composition/spike/README.md) found two things:
- the same E. coli fragment ends recur in every library across 20 months, "not generated by MNase in each reaction";
- the dose varies about 170-fold between dates.

Two readings fit, and the sources do not decide between them.
- **Carry-over from one enzyme lot.** Cole believes the same enzyme lot was used throughout and that E. coli DNA was "probably not spiked". Meers states that carry-over DNA "is cleaved to small mappable fragments that are released during digestion". That would predict reaction-specific ends. The recurrence of identical ends fits better if the carry-over DNA was already fragmented in the enzyme preparation.
- **A pre-fragmented commercial spike added to the stop buffer.** EpiCypher's E. coli Spike-in DNA is "digested and purified" E. coli DNA, added at 0.5–1 ng to the stop buffer (TDS, **V**). EpiCypher states that its own pAG-MNase "has very low E. coli DNA carryover". The lab's pipeline notes show CUTANA tooling and an E. coli index "Spike-in only" (`lab_notes/celery/cf-lab-pipeline-spec.md`), but they do not say which enzyme or stop buffer the adult libraries used.

The enzyme catalog number and lot, and the stop-buffer recipe for each collection date, would decide it. Under either reading, E. coli is added at a fixed amount per reaction, not per genome. Even within a date it measures G·(e·M + β) per reaction, and lysis is uneven. It can give at most a weak bound on x, not a per-nucleus scale.

**4.5 Genotype-linked lysis is a bias, not only noise.** Cole describes loss as "inevitably uneven". If mutant and control nuclei differ in fragility, for example through size, maturation or chromatin compaction, G differs systematically by genotype. Every per-reaction normalization (E. coli, end-added DNA, nuclei counted at the start) then carries a genotype bias that replication cannot average away. I found no published measurement of nuclear lysis rates during CUT&RUN in neurons. This is my inference from the model, not a reported result.

**4.6 DiffBind calls versus plotted tracks.** The Opus [lab_trace §4](../../../investigations/ub_composition/lab_trace/README.md) found that the lab's adult DiffBind scripts never call `dba.normalize`. It inferred DiffBind 3.16.0 from the environment and printed that version's defaults: full library size, no background, no spike-in. The 3.16.0 vignette states it the same way: "the default normalization in DBA uses library size normalization based on full library sizes". This agrees with Cole's statement that the DiffBind analysis does not use spike-in normalization. The differential calls are therefore on the depth scale, subject to the version inference in lab_trace. The plotted tracks and the deepTools heatmaps derived from them are on the percentile scale (Opus O1 provenance check). One manuscript thus uses two scales that differ by a genotype-dependent factor.

## 5. Retrospective strategy for the existing libraries

None of these steps recovers the per-nucleus amount. Together they show which conclusions depend on it.

**R1. Lead with scale-free contrasts.** A per-library scalar cancels in any comparison made within one library. Examples:
- active sites minus quiet chromatin;
- gained-peak share minus domain share;
- H3K27me3 gain at active sites with an H2AK119ub gain minus active sites without one. Opus already reports this last contrast for all four pairs.

These are the claims that need no normalization decision. State them first.

**R2. Report each class-level claim as a function of x and give its break-even value.** The per-genome change in class *r* equals its share change plus x. The table below uses Opus depth-scale shares for H2AK119ub only to show the arithmetic. It is not a new result; `norm_compare` owns the numbers.

| Class (Opus O1, depth scale) | Share change, log2 | Sign flips when x crosses | At lab x = −0.28 | At E. coli x = +0.225 | At ESC-size x = +0.58 |
|---|---:|---:|---:|---:|---:|
| DiffBind-gained peaks | +0.71 | −0.71 | +0.43 | +0.94 | +1.29 |
| Control active sites | +0.33 | −0.33 | +0.05 | +0.56 | +0.91 |
| Control H3K27me3-only domains | −0.165 | +0.165 | −0.44 | +0.06 | +0.42 |
| DiffBind-lost peaks | −0.51 | +0.51 | −0.79 | −0.29 | +0.07 |

The last column assumes a 1.5-fold rise in total, the low end of Fursova's ESC estimate. Kolovos's threefold rise by mass spectrometry corresponds to x ≈ +1.58, which would make every class in the table rise.

Lab-scale values agree with Opus's reported lab-scale numbers within rounding: active +0.060, domains −0.435, lost peaks −0.79. Across the full E. coli interval (−0.08 to +0.53), gained peaks rise and active sites rise. Lost peaks fall except at the very top of that interval. At an ESC-sized global gain, even DiffBind-lost peaks stop falling per genome.

The sign of the domain change is not identified, and neither is the sign at lost peaks once x approaches the ESC range. That is the honest status of the "heterochromatic loss" claim at the class level. x here contains e and β, so a per-genome change in *reads* is still not a change in *epitope*. The ESC values are a scale reference, not a prediction for neurons; the cerebellar blot was read as little change.

**R3. Obtain one orthogonal per-nucleus number for total H2AK119ub.**
- *Quantify the existing immunoblot* (manuscript Fig. S1C), if raw images exist. Normalize to total H2A or H3, or to total protein. Check that the loading is in the linear range (Taylor & Posch 2014). One blot without replicates gives a wide interval, but even ±25% would bound x to about [−0.4, +0.3].
- *If stored nuclei or histone extracts exist,* repeat the blot with at least three animals per genotype and a dilution series. Alternatively, run histone mass spectrometry (Kolovos 2020 used ArgC digestion; workflow in Sidoli 2016).

The global ratio applies to signal only. Combining it with read shares assumes a small background and uniform efficiency (e) across the genome. Say so when using it.

**R4. Use background-anchored scales only as labelled sensitivity analyses.** Candidates are background bins, a mouse BASIN panel built from the lab's IgG controls, and the mouse greenlist. Each makes the β-invariance assumption. Report the x it implies and check it against R3. A BASIN-style anchor panel also needs a check that its anchors carry no H2AK119ub in control libraries.

**R5. Check the records for any per-reaction measurement.** Look for nuclei counts after antibody incubation or digestion, post-CUT&RUN DNA yields (ng), and Qubit or TapeStation records. A DNA yield is G·(e·M + β) (times purification losses) and does not separate the factors. Nuclei counted at two time points would give a direct estimate of survival.

**R6. Differential calls.** Keep DiffBind's default for the existing calls. It is the depth scale and makes its assumption explicit. Add the background-bin and within-date E. coli versions as sensitivity analyses. Colando et al. (2025) suggest reporting the intersection across normalizations as a high-confidence set. In their two data sets, roughly half of called peaks were differentially bound under every method.

## 6. Prospective design

The aim is to measure each factor in §2 rather than assume it. The elements can be adopted separately. The table states what each adds.

| Element | What it measures | What it lets the lab conclude | What stays confounded | Precedent |
|---|---|---|---|---|
| **A. Genomes in the tube at the end of digestion.** Extract *total* DNA from each reaction (beads plus supernatant), as in the "total DNA extraction" CUT&RUN variant. Before removing large fragments, quantify mouse genome copies by qPCR of two or three single-copy loci against a genomic standard curve, or by shallow sequencing of a fixed fraction of the large-fragment pool (a CUT&RUN "input"). Fluorometric mass alone also counts spike and E. coli DNA | G<sub>i</sub> | Reads per genome present at digestion. Removes uneven and genotype-linked lysis | e, β | Meers 2019 (total-DNA protocol); Hu 2015 (W<sub>C</sub>/W<sub>X</sub> input ratio); Fursova 2021 (matched inputs, 10% of each ChIP, for cChIP-seq; a genomic DNA aliquot "to quantitate the consistency of spike-in cell mixing" for cnRNA-seq); Patel 2024 (input to "directly measure the sample/spike-in chromatin ratio") |
| **B. Defined spike DNA in the stop buffer** (commercial E. coli or yeast DNA, fixed mass, lot recorded). **Record** its amount and divide computationally rather than adjusting the amount to measured DNA. Recording keeps the measurement error of A separate and revisable | k<sub>i</sub> | With A: per-genome released fragments, G-free and k-free | e, β | EpiCypher TDS (0.5–1 ng in stop buffer, aim for ~1% of reads); CST yeast spike |
| **C. IgG or no-antibody tube per genotype per date, with A and B** | β<sub>i</sub> per genome and its shape g<sub>r</sub> | Whether untargeted background per genome differs by genotype. This measures b_ctrl/b_mut directly, the quantity O5 could not resolve | Assumes IgG background equals the untargeted component of target tubes. Untargeted CUT&Tag reads correlate with ATAC-seq (Thompson & Byrd 2025, a Tn5 assay); the cerebellar IgG tracks in O5 were near territory-shaped (0.95–1.37× in every class) | BASIN; greenlist; SEACR |
| **D1. Efficiency control for methyl marks:** SNAP-CUTANA K-MetStat panel before the antibody (the lab already used it in Parmar 2025) | e<sub>i</sub>·k<sub>i</sub> for that mark | With A: modification per genome for H3K27me3, H3K27me1 and H3K36me2/3 | Bead-bound nucleosomes do not experience nuclear compaction or lysis | SNAP-CUTANA guide §6.5; ICeChIP |
| **D2. Efficiency control for H2AK119ub:** no barcoded ubiquityl-nucleosome panel appears in the SNAP-CUTANA guide V1.2 (text search) or on the support page. Options: ask the vendor about a custom barcoded H2AK119ub1 nucleosome; or add Drosophila nuclei at nuclei counting if the antibody recognizes fly H2AK118ub (must be tested), measuring the fly-to-mouse genome ratio in the same input as A | e relative to a spike | Separates per-genome epitope change from efficiency change, to the extent the spike tracks neuronal nuclei | Spike nuclei may differ in lysis and compaction. Patel 2026 uses two spike species as a cross-check | Egan 2016 (fly chromatin plus anti-H2Av in each IP); Orlando 2014; Patel 2026 |
| **D3. Reference-mark tube from the same nuclei suspension** (for example total H2A or H3 CUT&RUN, with A) | Mark per genome relative to histone per genome | A per-nucleosome density analogous to ICeChIP's modification density | Separate tube, so it needs its own A. Assumes the reference is genotype-invariant | Guertin 2018; Grzybowski 2015 |
| **E. Replicate reactions from the same suspension** (at least two per animal) | Tube-level variance | Whether a 10–15% global change is detectable. The spike README shows that six date-matched pairs need SD ≤ 0.10 log2 for 10% at 80% power. Current same-date duplicates give 0.38 for the E. coli ratio | — | spike README |
| **F. Orthogonal per-nucleus total from the same nuclei preparations:** quantitative western (H2AK119ub/H2A, linear range, n ≥ 3 per genotype), histone mass spectrometry, or nuclear flow cytometry with anti-H2AK119ub, DAPI and a neuronal gate, normalized to total histone as in EpiTOF | Total M per genotype, independent of CUT&RUN chemistry | Arbitrates when CUT&RUN-internal estimates disagree. Gives the global scale for read shares | No genomic resolution. Antibody specificity for flow must be validated | Kolovos 2020; Sidoli 2016; Cheung 2018; Taylor & Posch 2014 |
| **G. Processing design:** process genotypes in pairs on the same day in randomized order; count intact nuclei before the antibody and after digestion | Survival per tube | Direct estimate of lysis, independent of A | — | — |

**What "DNA remaining at the end" should mean.** Only the first point is sourced. The others are my assumptions about how lysed nuclei behave in the tube, and the lab should check them, for example by counting intact nuclei and measuring DNA in the wash fractions once.
- *Sourced.* Released fragments are a small fraction of the DNA. Skene et al. (2018) state that "the vast majority of DNA is left behind". The genomes are therefore in the bead-bound pellet.
- *Assumption.* Nuclei that lysed and were washed away before pA/G-MNase activation contribute neither reads nor remaining DNA. Counting the DNA at the end would then handle them correctly.
- *Assumption.* Nuclei that lysed during digestion may leave chromatin on the beads or in the supernatant, and it may be cut. Measuring total DNA in the whole tube (pellet plus supernatant) at the stop step is then the closest available denominator for "genomes whose chromatin could be cut". Measuring only the pellet after removing the supernatant could undercount those genomes.
- *Assumption.* Chromatin from lysed nuclei is cut with the same efficiency as chromatin in intact nuclei. If it is not, the genome count corrects G but leaves a lysis-dependent e. Only an efficiency control (D) or an orthogonal total (F) can detect that.
- *Required in any case.* The measurement must be species-specific, by qPCR or sequencing, because any spike DNA added in the stop buffer is also in the tube.

**Minimum useful design.** A + B + E, with C on each date, measures reads per genome and the background per genome. It answers whether total H2AK119ub signal per genome changes in mutant nuclei, apart from capture efficiency. Adding D answers the efficiency question. F is the independent arbiter. One experiment with A–C and F on fresh adult cerebellum (for example 3–4 animals per genotype, two reactions each) would directly test the class-level claims in §5 R2.

## 7. Limitations of this review

- The search was targeted, not systematic. I used Europe PMC queries, four web searches and citation chasing from BASIN and Patel 2024 ([logs/commands.md](logs/commands.md)). Vendor material is promotional and is marked as such.
- Three 2026 bioRxiv preprints (Ambani, BASIN, GNOMES) are not peer reviewed. Ambani v1 and v2 differ in wording; claims here cite both.
- Orlando 2014, Jin 2020, Chen 2015 and Skene 2018 are abstract-only here. Statements about the ChIPseqSpikeInFree algorithm come from its README (retrieved and grepped).
- The reasoning in §6 about where lysed nuclei's DNA ends up is labelled as assumption, not sourced.
- "Assumed invariant" entries are my reading of each method against the model in §2, not statements by the authors, except where quoted.
- The arithmetic in §5 R2 reuses Opus depth-scale shares. It shows how the inference depends on x. It is not an independent estimate.
- I found no literature on uneven nuclear lysis in CUT&RUN, and no application of siQ-ChIP or measured-genome calibration to CUT&RUN. Absence in a targeted search does not establish that none exists.
