# Review - Opus Freshread - Overview

<!-- research/reviews/opus_freshread/README.md -->
# Fresh read of OPUS_REPORT.md: what a busy reader will take away, and where it could mislead

Delegated read-only review for primary Opus 5.5, December 19, 2026, about 13:07–13:40 UTC. Opus 5.5 subagent, role: a chromatin biologist new to the project.

- **Version read.** `research/OPUS_REPORT.md`, md5 `6ff5f7a2ea5f8ba7dee66232f05a1481`, 20,121 bytes, modified 13:07:34 UTC, research Git HEAD `31b01a2`. The earlier fact-check audited an older version (md5 `af0f794a…`).
- **Later change.** While I was writing, commit `7fc691a` (13:16:17 UTC, md5 `e7b7f892…`) changed one sentence in the H3K27me3 bullet of finding 3 and nothing else (`git diff 31b01a2 7fc691a -- OPUS_REPORT.md`). Item 17 and rewording 6 quote the new sentence. Every other quote is identical in both versions.
- **Files written.** This README, and one scratch file holding my cold notes before I opened any evidence: `/data2/codex/work/scratch/claude-1000/-data2-codex/4632e8ff-15b6-45b6-9a22-f3e59eb1bde7/scratchpad/freshread_cold_notes.md` (written 13:07:52). Section 1 reproduces it unchanged.
- **Limits observed.** No messages sent, no existing file edited, no computation beyond reading tables already on disk.
- **Evidence read after the cold pass.** [ub_composition README](../../investigations/ub_composition/README.md), [lab_trace](../../investigations/ub_composition/lab_trace/README.md), [other_assays](../../investigations/ub_composition/other_assays/README.md), [specific](../../investigations/ub_composition/specific/README.md) (first 120 lines), [spike](../../investigations/ub_composition/spike/README.md) and [esc_control](../../investigations/ub_composition/esc_control/README.md) summaries, [temporal_order held-out summary](../../investigations/temporal_order/results/heldout_summary.tsv), [panel D data](../../investigations/ub_composition/results/figure_panelD.tsv), [share changes in percentage points](../../investigations/ub_composition/other_assays/results/share_change_pp.tsv), the main figure and its code, [register section "Opus 5.5 overnight continuation"](../../memory/hypotheses.md), [red team](../opus_redteam/README.md), [fact-check](../opus_factcheck/README.md), and the Bap1 manuscript text around Figure 1 and the Methods normalization paragraph (`repos/astra-sources/research/bap1-paper.md`, lines 120–132, 240–252, 499).

## 1. Cold read (before opening any evidence)

Reproduced verbatim from the scratch file. The title line is omitted, and a `diff` confirmed the rest is identical.

```
(a) Takeaways the author wants:
1. Lab percentile (p99) normalization imposes a per-library genotype offset: mutant H2AK119ub tracks are pushed down ~0.28 log2 (~17%) relative to depth; H3K27ac/H3K27me3 pushed up. So class-level "loss everywhere else" on lab scale is partly a reference artifact. Manuscript's Methods defence of the scale does not hold.
2. On depth scale, H2AK119ub gains at active elements scale with activity (H3K27ac decile), with parallel H3K27ac loss; ~half present at P12.
3. Clearest Polycomb-domain loss is H3K27me3 (depth scale, robust to region set), hidden on lab scale. H2AK119ub domain-specific loss is unresolved (depends on background model). Hox: ub and RING1B fall, K27me3 kept.

(b) Established vs open (as I read it):
- Established: tracks were percentile-normalized (identical p99); offset relative to depth exists and is genotype-dependent; relative ub gain at active sites, graded by activity; K27me3 relative loss from domains.
- Open: absolute per-nucleus amounts (E. coli fails, blot unquantified); whether submitted Fig 1 used these tracks; whether heterochromatin loses ub specifically; temporal order.

(c) Confusions / likely misreads:
- "depth scale" sounds like ground truth; it is also an assumption (constant total reads incl. background). Finding 1 headline ("not a neutral reference") invites reader to treat depth as neutral.
- Jargon: dilution null, signal-fraction null, quiet chromatin, share, class, date-paired, "points of library share", O1/O2/O3.
- "Control-defined classes account for 36-58% of it" unclear.
- "as H2AK119ub-dependent PRC2 recruitment would predict" reads causal.
- "Bap1 loss moves H2AK119ub toward active elements" — "moves" implies redistribution of a fixed pool, which finding 5 says is unknown.
- Active-site gain "nearly vanishes on lab scale at class level (+0.06)" — the lab's headline result nearly disappears on the lab's own scale? Needs explanation, PI will be alarmed/confused.
- "one pair is -0.01" for K27me3 domain loss: 3/4 pairs; headline "all four pairs" vs "one pair -0.01" conflict.
- Quiet chromatin falls ~-0.16 on depth scale too; reader may miss that depth scale also shows a general loss.
- H3K27ac offset dates heterogeneous (-0.04, +0.35, +0.16).
- E. coli: +0.23 H2AK119ub CI spans 0; why H3K27me1 relevant unclear.
- Finding 4's "H2AK119ub-specific" undefined; chemosensory clusters map poorly -> artifact caveat.
- "Figure 1 1J/1K, 1M/1N" letters; "1C/2E" in correction register refers to Hi-C paper, different manuscript — ambiguity.
- Numbers mixing per-gene median, ratio of sums, pooled vs paired.
```

## 2. Does the evidence match the cold read?

**The three takeaways are what the evidence supports, with one shift of emphasis.** The offset (takeaway 1) is a deterministic property of the plotted tracks and was reproduced by three implementations on the same files. The activity-graded share gain (takeaway 2) survived every adversarial check the red team ran. The H3K27me3 domain share loss (takeaway 3) holds with region sets not called from the compared libraries. The shift: the evidence is more even-handed about scales than the report's opening suggests. The investigation README says plainly that "no scale is privileged by these data". The report's first headline reads as "the lab's scale is wrong, the depth scale is right", and a PI will read it that way.

**What the evidence establishes, in the order a PI would care about it.**

1. *Established (arithmetic on these libraries).* Mutant H2AK119ub tracks are scaled lower than controls relative to read depth on every collection date. On the lab scale the class-level losses in H3K27me3 regions, gene bodies and unmarked DNA are two to three times larger than on the depth scale: H3K27me3-only domains −0.165 → −0.435, quiet gene bodies −0.21 → −0.48, quiet intergenic −0.13 → −0.40. The DiffBind gained and lost peak sets keep their direction on both scales. This last point is in the lab_trace table but not in the report.
2. *Strongly supported, relative only.* A larger fraction of H2AK119ub reads falls at and around active elements in mutants, and the increase grows with control H3K27ac. It is nucleosomal and replicates on all four dates.
3. *Supported, relative only.* The H3K27me3 share in its own domains falls from 33.9% to 28.8% of reads.
4. *Unresolved.* Whether Polycomb domains lose H2AK119ub per nucleus, or more than the rest of the genome. Against all unmarked chromatin the domain change is zero on average (−0.001); other comparators give losses or gains. Whether the submitted volcano panels used these tracks. Temporal order. Whether the gain happens in the deleted cells.
5. *Exploratory.* The megabase map. Part of it may be a genotype difference in signal-to-background (red team; specific/ flags this as its most review-worthy reading).

**Facts in the evidence that a PI needs and the report omits.**

- **Half of all H2AK119ub reads sit in unmarked chromatin.** In controls 48.8% of readable H2AK119ub fragments fall in "quiet" chromatin (43.7% in mutants), against 9.1% in H3K27me3-only domains and 10.2% at active sites ([share_change_pp.tsv](../../investigations/ub_composition/other_assays/results/share_change_pp.tsv)). Whether those reads are signal or background is the crux of finding 3. The report never gives this number.
- **On the simplest null, domains and unmarked DNA move together on every date.** The domain-minus-quiet contrast is +0.036, −0.042, +0.013 and −0.010 on the four dates; the t interval is ±0.05. other_assays reports a consistency check: a factor fitted on quiet chromatin (0.894) also predicts the excess-over-territory ratios of the H3K27me3-only class (0.840 expected, 0.844 observed) and the bivalent class (0.872, 0.883). That check restates the same contrast in another form and adds no independent evidence. A PI should still see that domains and all unmarked DNA change by the same amount before seeing the larger values from other comparators.
- **The lab's Methods give a specific reason for rejecting spike-ins:** neuronal nuclei lyse and aggregate unevenly over the two-day protocol, and spike-in ratios vary between batches (bap1-paper.md line 499). The report's first proposed test is spike-in CUT&RUN and does not engage with this. Cole will raise it first.
- **Sample structure.** H2AK119ub: 12 adult libraries from four collection dates, one or two per genotype per date, sexes and ages differing between dates. "4/4 dates" is the whole of the biological replication, and no p-values are given. H3K27me3: 4 v 4, all male, three dates, realigned from public FASTQs. RING1B: two preparation dates, one with a single pair, crosslinked, sex and age unknown, duplication differing about twofold within pairs. P12: two dates. All shares are computed on the 55% of autosomes readable on the lab's hard-masked mm10. Ctrl3 may be a Cre-positive control.

## 3. Where the report could mislead

Each item gives the problem type and the evidence. Items marked ★ are covered by a rewording in section 4.

### Scale and normalization

1. ★ **Overstated asymmetry between scales (finding 1 headline).** "The lab's percentile normalization is not a neutral reference" invites the reader to treat the depth scale as neutral. Depth is also a closure scale. It assumes equal total reads, background included, in both genotypes. The report reaches this point only in finding 5.
2. ★ **"On the H2AK119ub scale every class without gains appears to lose, including chromatin with no mark at all."** On the depth scale these classes also lose: domains −0.165, quiet −0.16. On any equal-total scale, gains elsewhere force losses. The lab scale enlarges them to about −0.44. It changes the sign for flanks (+0.16 → −0.11) and other control ub peaks (+0.20 → −0.08), and it nearly erases the class-wide active-site gain (+0.33 → +0.06). DiffBind-up (+0.72 → +0.45) and DiffBind-down (−0.51 → −0.78) keep their direction ([lab_trace §3](../../investigations/ub_composition/lab_trace/README.md)). As written, a PI could conclude either that the unmarked-DNA loss is an artifact of the lab scale or that the lab's peaks are artifacts. Both readings are wrong.
3. **"It shifts every mutant library."** For H3K27ac one of three dates is −0.04, which is essentially no shift. The H2AK119ub dates range from −0.17 to −0.44.
4. **"Each mutant library moves by one factor relative to sequencing depth."** This is opaque. What is compared is the ratio of total plotted signal, mutant over same-date control, against equal totals.
5. **"Control-defined classes account for 36–58% of it. The remainder comes from mutant-gained peaks entering the top percentile."** No procedure is given. The red team's meaning: removing control-defined active, flank and other-ub bins from the percentile population removes 36–58% of the offset. Removing DiffBind-up peaks removes nearly all of it, but those peaks were called from the same libraries.
6. **"Confirmed by three independent recomputations."** These are three implementations on the same tracks. A PI may read "independent" as biological replication. Same issue with "Verified three times" in the table.
7. **"The script also differs from the Methods text."** The differences should be named. The script has no local-maxima step. It masks 158 intervals (1.0 Mb), where the Methods describe 271 peaks. The runs were chained with Ctrl1 as reference, so "<10%" describes only the last run.
8. **Blot row of the defence table: "It also does not favour any particular normalization."** This sentence is defensible as written. Do not reinstate the withdrawn claim that "the immunoblot supports the depth scale". The red team gave a narrower conditional: "total unchanged" maps onto the depth scale *only if* the non-H2AK119ub background fraction is equal between genotypes. For the lab scale to equal a specific-signal scale with unchanged totals, mutant libraries would need much less background (for example 30% against 15%), and no measurement here supports that. If the report says anything more, it should quote that conditional and attribute it to the red team. Otherwise the sentence can stay.
9. **Defence table row 4: "−0.35 beyond the block".** The register withdrew "block". Write "beyond the average change of all unmarked chromatin".
10. ★ **Figure 1 bullets.** "Quiet windows behave alike" omits the matched-density result: H3K27me3 regions fall 0.33–0.38 further than unmarked windows of equal control density. "The gain is real on the depth scale" uses "real" for a relative quantity. Every 1J/1M/1N number is the delegate's reimplementation, not the lab's notebook output. The report says this once, but the bullets read as "the lab scale gives".
11. **Lab-scale table for other marks: "Directions mostly survive."** H3K27ac at active sites goes from −0.23 to −0.04, which nearly vanishes. Across all three marks the lab scale shrinks changes at a mark's own strongest sites and enlarges changes in the opposite compartment. H2AK119ub losses at heterochromatin grow. H3K27ac gains at H3K27me3 domains grow (+0.35 → +0.51). H3K27me3 gains at active chromatin grow (+0.62 → +0.84). This is arithmetic from the table already in the report, and it bears directly on the paper's "reciprocal" framing. State it.

### Finding 2

12. ★ **"Bap1 loss moves H2AK119ub toward active regulatory elements … in proportion to element activity."** "Moves" implies relocation of a fixed pool. Finding 5 says that is unknown, and in Bap1-KO ESCs the same share pattern sits on a genome-wide rise. "In proportion" implies a ratio. Panel D shows a monotone rise from +0.08 to +0.46.
13. ★ **Two missing caveats** ([red team, claim 2](../opus_redteam/README.md)). First, cell autonomy cannot be tested: 17,813 of 17,831 CRE-overlapping elements draw at least half their P63 accessibility from granule nuclei. Second, H3K27me1 from other animals also gains share in element bodies in proportion to H3K27ac. That could be a change in H3K27 state or a mark-specific technical effect. The 0–2 kb ring gain is H2AK119ub-specific.
14. ★ **"About half of it is present at P12 … 46% … 33%."** "It" reads as the +0.33 class effect or the decile slope. The 46% actually refers to about 3,650 elements selected for adult ub-up and ac-down. A reader will also see 46 > 33 as weak evidence that the ubiquitin change comes first, and no comparison of the two fractions was made. The adult held-out estimates vary across the 36 splits (ub +0.83 to +1.13, ac −1.02 to −1.59), which is wide relative to that difference ([heldout_summary.tsv](../../investigations/temporal_order/results/heldout_summary.tsv)). P12 rests on two collection dates.

### Finding 3

15. ★ **"In adult mutants it leaves its own domains in all four pairs, −0.24 log2 (5 points of library share). There are three collection dates, and one pair is −0.01."** The −0.01 belongs to a different quantity, the domain-minus-quiet contrast. Pair 3's raw share change is −0.09; the per-pair raw values are −0.25, −0.29, −0.09 and −0.32. "5 points" has no base: the domain share falls from 33.9% to 28.8% of reads. "Leaves" is causal-sounding for a share.
16. **"−0.29 … −0.21 … −0.32 … −0.34 … −0.17."** These are three different contrasts placed side by side. The −0.32, −0.34 and −0.17 are domain-minus-quiet values with active and bivalent bins removed. Their like-for-like baseline is −0.32 (adult control peaks), not the −0.24 share above them. "Even mutant-defined peaks, which would bias toward mutants" leaves the direction unclear. Selecting on mutant signal favours domains that kept H3K27me3, so a loss there is conservative.
17. ★ **"The gains are at sites gaining H2AK119ub (+0.56) and at active sites (+0.64). Active sites that also gain H2AK119ub gain more H3K27me3 (+1.14) than active sites without an H2AK119ub call (+0.48), as H2AK119ub-dependent PRC2 recruitment would predict."** This is the 13:16 version. The added within-active comparison is useful. The no-call cells start more depleted, so extra accessibility-biased background would raise them more, not less. These are still log ratios of small shares. Active sites go from 1.7% to 2.6% of reads on 4.5% of the territory, so they remain below an even spread. In percentage points, the share lost from domains spreads widely: other control ub peaks +1.8, quiet chromatin +1.4, flanks +1.3, active +1.0. The pair with the largest active-site rise (p2) had the lowest mutant alignment rate, and other_assays flags part of that rise as possibly technical. "As … would predict" reads as support for a mechanism. The H3K27me3 and H2AK119ub libraries are also not matched animal-for-animal: two of the three H3K27me3 dates coincide with H2AK119ub dates.
18. ★ **The H2AK119ub comparator list shows only values at or below zero.** It omits +0.21 (B compartment, matched on PC1 and distance) and +0.08 to +0.16 (local ±250 kb surround), both in panel C or the README. It also omits the 49% quiet-read denominator and the per-date agreement on the dilution null (section 2).
19. ★ **"The same share method detects the published domain depletion in Conway et al.'s Bap1-KO ESCs (−0.44)."** That ESC value uses the pooled-quiet comparator, on which the cerebellum gives −0.001. The equal-density comparator was not applied to the ESC data. Placed after three comparators, the sentence leaves the reader unable to tell which cerebellar number it should be set against.
20. **"−0.33 to −0.38 against quiet chromatin of equal density."** The comparator is the dense upper tail of unmarked chromatin. About 80% of strict quiet windows fall in the four lowest density deciles. The region set is all late H3K27me3 peaks, not the H3K27me3-only class. specific/ used a different density definition and found thinner support (domains −0.14 to +0.01 against quiet +0.22 to +0.26 beyond the global quiet change).
21. ★ **Hox: "H2AK119ub (−0.63) and RING1B (−0.66) fall on every adult date."** The raw RING1B −0.66 is mostly a library-wide loss of RING1B enrichment that lowers every enriched class in order of control enrichment. Beyond that loss the Hox decrease is −0.34. "Every adult date" means two preparation dates for RING1B. Against the local ±250 kb surround, HoxA (4/4 dates) and HoxB (3/4) still fall, while HoxC and HoxD do not. That distinction matters if the lab uses Hox as its example of a specific loss.

### Finding 4

22. ★ **"Quiet chromatin … rises within about 20 kb of active elements."** By the class table, "quiet" means more than 5 kb from any peak. Panel B uses the `excl_ctrl_me3_and_diffbind_ub` set. In `sensitivity/code/summarize_variants.py` that set drops only bivalent, H3K27me3-only and unreadable bins and DiffBind ub peaks. It therefore keeps active, flank and other-control-ub-peak bins at every distance; I checked the class codes in the code. The report's panel table nevertheless labels it "Quiet chromatin by distance". The +0.36 at 5–10 kb is intergenic only; inside gene spans the same stratum is −0.09. lab_trace found that strict quiet windows at matched density are roughly flat. It concludes: "Treat 'quiet chromatin with signal gains' as not established."
23. ★ **"H2AK119ub-specific."** The strongest loss bins all lie in the least-mappable 16% of megabases. On 2024-01-03 an H3K27ac pair probably from the same animals shares the loss tail (−0.54). Density plus a generic background proxy explains 38–50% of the map (red team), not the quarter to a third the README quotes. A sex or date-pair component replicates at r 0.50. Of these the report carries only "map poorly".

### Finding 5 and later sections

24. **E. coli.** The paragraph is accurate. It could add the detectable change at the observed spread: about 27–49% for 80% power ([spike](../../investigations/ub_composition/spike/README.md)). That tells a PI immediately why this route cannot settle a 10–17% question.
25. **Next test 1 (spike-in CUT&RUN)** does not address the Methods' objection (item in section 2). See section 5.
26. **Assessment of Astra: "probably secondary to reduced progress of de novo methylation".** This is an untested mechanistic conjecture in a document going to the PI. Label it as such or drop it.
27. **Opening paragraph.** It is process information (session ID, advisor, files) placed before any science. It says "I left Astra's … memory files unchanged" and in the next sentence points to the Opus section appended to `memory/hypotheses.md`, a memory file. The fact-check suggested "MEMORY.md, STATUS, CONTINUATION and FINDINGS unchanged; the Opus section is appended to hypotheses.md." O1, O2 and O3 are never defined in the report.
28. **Evidence-level column.** "Strongly supported" and "Verified three times" carry no units. Add "(4 collection dates)" or "(same tracks, three implementations)".
29. **"Hi-C 1C/2E" in the correction-register bullet** refers to the Hi-C paper. A reader moving straight from the Bap1 Figure 1 discussion may take it as Bap1 Figure 1C/2E. Say "Hi-C paper Figures 1C and 2E".
30. ★ **"What survives" and "PRC1 and PRC2".** A PI reads these lines last and remembers them, and they drop every qualifier the findings carry. "H2AK119ub moves toward active elements in proportion to their activity", "H3K27me3 leaves Polycomb domains", "The Hox clusters lose H2AK119ub and RING1B but keep H3K27me3" and "H3K27me3 is retained" all read as per-nucleus, causal statements. None says "share of library". "Both changes are present by P12" drops the selected-element qualifier. The list also omits the one point that most reassures the lab: the DiffBind gained and lost peak sets keep their direction on both scales.

### Jargon a lab biologist will not know

The report should define these once, near the top. Suggested definitions:

| Term | Plain definition |
|---|---|
| share | The fraction of one library's unique, MAPQ ≥ 30 autosomal fragments that fall in a region class, counted on the 55% of autosomes readable on the lab's hard-masked mm10. Effects are log2 of mutant share over control share within a collection date. |
| depth scale | Comparing shares. This is equivalent to normalizing to total reads, which is DiffBind's default. It assumes equal totals, background included. |
| lab (percentile) scale | Tracks scaled so that the 99th percentile of 50 bp bins is identical in every library. |
| quiet chromatin | Readable DNA more than 5 kb from any control peak of H3K27me3, H3K27ac, H3K4me3, ATAC or H2AK119ub. |
| dilution null | Gains at some sites take reads from everything else in proportion, so every non-gaining region, unmarked DNA included, falls by the same factor. |
| signal-fraction null | Reads in unmarked DNA are non-specific background. Compare each class's enrichment above that background, so that a lower signal-to-background ratio in one genotype is not read as a loss. |
| collection date | One CUT&RUN batch holding one or two libraries per genotype; the unit of replication. |
| closure | Shares sum to one, so any gain must appear as a loss somewhere else. |

## 4. Ten rewordings, in priority order

Each gives the current sentence and a replacement. Numbers come from the linked tables.

**1. Finding 1 headline and lead (scale symmetry).**

> Current: "**The lab's percentile normalization is not a neutral reference, and it shifts every mutant library.** … When Bap1 loss changes the strongest bins, each mutant library moves by one factor relative to sequencing depth (log2, mean of date-paired values):"

> Replacement: "**The lab's percentile normalization and read-depth normalization disagree by a factor that depends on genotype, so class-level changes depend on which scale is used.** Equalizing the 99th percentile of 50 bp bins multiplies each library by one number. Bap1 loss changes which bins make up that top 1%. Mutant libraries are therefore scaled differently from same-date controls than they would be on an equal-read-depth scale (log2 mutant/control, mean over collection dates):" Keep the per-mark list, and add "(on every date each mutant sits below each control)" after H2AK119ub and "(one of three dates −0.04)" after H3K27ac. End the list with: "Neither scale measures amount per nucleus: the depth scale assumes equal totals, background included."

**2. What the offset does and does not change.**

> Current: "Each shift runs opposite to the change at the mark's strongest peaks. On the H2AK119ub scale every class without gains appears to lose, including chromatin with no mark at all."

> Replacement: "Each shift has the opposite sign to the change at the mark's strongest peaks. Whatever happens in the top 1% of bins is therefore carried, reversed, onto every other region. For H2AK119ub this changes sizes, not the called peaks. Relative to depth, H3K27me3-only domains and unmarked chromatin both fall about 0.16 log2, which gains elsewhere force on any equal-total scale. On the lab scale both fall about 0.44. Two classes change sign: 5 kb peak flanks (+0.16 → −0.11) and other control H2AK119ub peaks (+0.20 → −0.08). The class-wide gain at control active sites shrinks from +0.33 to +0.06. The DiffBind gained and lost peak sets keep their direction on both scales (gained +0.72 depth, +0.45 lab; lost −0.51, −0.78)."

**3. Finding 2 headline, with the two missing caveats.**

> Current: "**Relative to library depth, Bap1 loss moves H2AK119ub toward active regulatory elements and their surrounding kilobases, in proportion to element activity.**"

> Replacement: "**After Bap1 loss a larger fraction of each H2AK119ub library falls at active regulatory elements and the kilobases around them, and the increase is larger at more strongly acetylated elements.** This is a change in share. It fits redistribution of a fixed amount and also fits a genome-wide rise in which active elements rise most, as in Bap1-KO ESCs." Add a bullet: "Two limits (red team). Nearly every element draws most of its accessibility from granule nuclei, so these data cannot show the gain happens in deleted cells. H3K27me1 from other animals also gains share in element bodies in step with H3K27ac. That may reflect a change in H3K27 state or a mark-specific technical effect; H3K4me3 and H3K27ac do not show it, and the 0–2 kb ring gain is specific to H2AK119ub."

**4. P12 timing.**

> Current: "About half of it is present at P12. At the two measured ages there is no evidence that it precedes the H3K27ac loss: at the same elements P12 already shows 46% of the adult H2AK119ub gain and 33% of the H3K27ac loss."

> Replacement: "At about 3,650 elements selected for the adult pattern (H2AK119ub up and H3K27ac down on half the adult dates), P12 mutants from other litters already show both changes. H2AK119ub is +0.46 against +1.00 on held-out adult dates, and H3K27ac is −0.43 against −1.30. The two fractions (46% and 33%) were not formally compared, and the adult estimates vary across selection splits (H2AK119ub +0.83 to +1.13, H3K27ac −1.02 to −1.59). These data do not show either change arriving first. Two ages from different animals, with P12 from two collection dates, cannot order events within cells."

**5. The H3K27me3 bullet of finding 3: headline, lead, and where the share goes.**

> Current: "**H3K27me3, not H2AK119ub, shows the clearest loss from Polycomb domains.** … In adult mutants it leaves its own domains in all four pairs, −0.24 log2 (5 points of library share). There are three collection dates, and one pair is −0.01."

> Replacement: "**Of the Polycomb marks measured, H3K27me3 shows the clearest shift of library share away from its own domains. For H2AK119ub the answer depends on an untested assumption about background.** … In adult mutants the fraction of H3K27me3 reads in control H3K27me3-only domains falls from 33.9% to 28.8% (log2 −0.24). This rests on four mutant/control pairs from three collection dates, all male; per pair −0.25, −0.29, −0.09 and −0.32. Against unmarked chromatin the domain change is −0.29 (per pair −0.29, −0.46, −0.01, −0.41)." In the next sentence, label −0.32, −0.34 and −0.17 as "domain minus unmarked chromatin, active bins removed; −0.32 with the adult control peaks used above". Replace "which would bias toward mutants" with "which favour domains that kept H3K27me3 in mutants, so a loss there is conservative".

> Current (13:16 version): "The gains are at sites gaining H2AK119ub (+0.56) and at active sites (+0.64). Active sites that also gain H2AK119ub gain more H3K27me3 (+1.14) than active sites without an H2AK119ub call (+0.48), as H2AK119ub-dependent PRC2 recruitment would predict."

> Replacement: "The 5.1 points of library share lost from domains spread widely: other control H2AK119ub peaks +1.8 points, unmarked chromatin +1.4, peak flanks +1.3 and active sites +1.0. Relative to their small starting shares, the largest increases are at sites that gain H2AK119ub (5.3% → 7.8% of reads, log2 +0.56) and at active sites (1.7% → 2.6%, +0.64, still below an even spread over their 4.5% of territory). Within active sites, H3K27me3 rises more where H2AK119ub also rises (+1.14) than where it has no call (+0.48), in all four pairs. Extra accessibility-biased background would favour the no-call sites instead. This matches the manuscript's locus-level report that some H2AK119ub gains acquire H3K27me3. It is consistent with H2AK119ub-dependent PRC2 recruitment but does not test it. The H3K27me3 and H2AK119ub libraries are not matched animal-for-animal, and the pair with the largest active-site rise had the lowest mutant alignment rate."

**6. "What survives" and the PRC1/PRC2 bullet: the lines a PI reads last.**

> Current: "**PRC1 and PRC2.** … The clearest class-level change is H3K27me3 leaving Polycomb domains, with gains at sites gaining H2AK119ub. At Hox, H3K27me3 is retained while RING1B and H2AK119ub fall." and "**What survives.** H2AK119ub moves toward active elements in proportion to their activity, and H3K27ac falls at the same elements; both changes are present by P12. H3K27me3 leaves Polycomb domains and rises at sites gaining H2AK119ub. The Hox clusters lose H2AK119ub and RING1B but keep H3K27me3."

> Replacement: "**PRC1 and PRC2.** … The clearest class-level Polycomb change is a lower share of H3K27me3 reads in Polycomb domains (33.9% → 28.8%), with higher shares at sites gaining H2AK119ub. At Hox, the H3K27me3 share is unchanged while the H2AK119ub and RING1B shares fall." and "**What survives, as shares of each library (none of these is a per-nucleus amount).**
> - The DiffBind gained and lost H2AK119ub peak sets change in the reported directions on both the depth and the lab scale.
> - A larger fraction of H2AK119ub reads falls at active elements, more so at more acetylated elements, and H3K27ac falls at the same elements. At elements selected for the adult pattern, both changes are already partly present at P12.
> - Relative to depth, a smaller fraction of H3K27me3 reads falls in Polycomb domains and a larger fraction falls at sites gaining H2AK119ub. On the lab scale the domain change nearly disappears.
> - At the Hox clusters the H2AK119ub share falls, RING1B falls beyond its library-wide loss of enrichment, and the H3K27me3 share is unchanged.
> - Open: whether Polycomb domains lose H2AK119ub per nucleus, or more than unmarked chromatin."

**7. The H2AK119ub domain comparators, complete, with the denominator.**

> Current: "**H2AK119ub.** Whether H3K27me3 domains lose H2AK119ub specifically is unresolved. The answer depends on whether quiet-chromatin reads count as H2AK119ub signal or as background: −0.001 under the dilution null; −0.33 to −0.38 against quiet chromatin of equal density; −0.57 under the signal-fraction null. The same share method detects the published domain depletion in Conway et al.'s Bap1-KO ESCs (−0.44)."

> Replacement: "**H2AK119ub.** Whether H3K27me3 domains lose more H2AK119ub than the rest of the genome is unresolved. About half of all control H2AK119ub reads (48.8%) fall in unmarked chromatin, against 9.1% in H3K27me3-only domains. The answer therefore turns on whether those unmarked reads are H2AK119ub signal or non-specific background. Domains minus comparator, log2:
> - all unmarked chromatin, assuming gains simply dilute everything else: −0.001 (per date −0.04 to +0.04);
> - unmarked chromatin at the same compartment score and distance from activity: −0.15 in A, +0.21 in B;
> - the upper tail of unmarked chromatin, matched on control H2AK119ub density: −0.33 to −0.38;
> - unmarked chromatin within ±250 kb: +0.08 to +0.16;
> - treating unmarked reads as background and comparing enrichment above it: −0.57.
>
> On the first comparator the same calculation gives −0.43 and −0.45 in Conway et al.'s Bap1-KO ESCs, against −0.001 in cerebellum."

**8. Hox.**

> Current: "**Hox clusters.** As shares of each library, H2AK119ub (−0.63) and RING1B (−0.66) fall on every adult date, and H2AK119ub already falls at P12. H3K27me3 stays (−0.07)."

> Replacement: "**Hox clusters.** The H2AK119ub share falls at all four clusters on all four adult dates (mean −0.63) and already at P12 (−0.45). Against their own ±250 kb surroundings, HoxA (4/4 dates) and HoxB (3/4) still fall; HoxC and HoxD do not. The raw RING1B share falls −0.66, but most of that is a library-wide loss of RING1B enrichment that lowers every enriched class. Beyond it, the Hox decrease is −0.34 (4/4 pairs from two preparations). The H3K27me3 share at Hox is unchanged on average (−0.07, mixed signs)."

**9. Finding 4.**

> Current: "**Quiet chromatin has a reproducible, H2AK119ub-specific megabase pattern.** It rises within about 20 kb of active elements and falls with distance from them."

> Replacement: "**Away from peaks, the mutant/control H2AK119ub share varies reproducibly between megabases.** In intergenic DNA more than 5 kb from any peak, the share is higher near active elements (+0.36 at 5–10 kb) and lower far from them (−0.29 beyond 500 kb). Inside gene spans the near-element rise is absent (−0.09 at 5–10 kb). 1 Mb maps agree between collection dates (r 0.91–0.96). Other marks mostly do not share the pattern, with two exceptions. The strongest losses lie in the least-mappable sixth of the genome. On one date (2024-01-03), an H3K27ac pair probably from the same animals shares them. Control density plus a generic background proxy explains 38–50% of the map, so part of it may be a genotype difference in signal-to-background." In the panel table, relabel B as "Bins outside control H3K27me3 and DiffBind H2AK119ub peaks, by distance to the nearest control H3K27ac peak. Includes active, flank and other control H2AK119ub-peak bins, so strata under 5 kb are mostly elements and their flanks."

**10. Figure 1 consequences.**

> Current: "*Heterochromatin (1J/1K).* On H3K27me3 regions the lab scale gives −0.45 by ratio of sums and the depth scale −0.15. Quiet windows behave alike (−0.46 and −0.15)." and "*Active sites (1G/1H).* The gain is real on the depth scale. On the lab scale it nearly vanishes at class level (+0.06) but survives at the strongest sites."

> Replacement: "*Heterochromatin (1J/1K; reimplemented here, since the lab's notebooks were not found).* Summed over late H3K27me3 peak regions, H2AK119ub falls −0.45 on the lab scale and −0.15 relative to depth. Sampled unmarked windows of the same width fall by the same amounts (−0.46, −0.15). Against unmarked windows of equal control H2AK119ub density, H3K27me3 regions fall a further 0.33–0.38. The scale roughly triples the apparent loss. A residual difference from equally dense unmarked DNA remains, and shares cannot say which side moved." and "*Active sites (1G/1H).* Relative to depth, all control active sites gain +0.33. On the lab scale the class-wide average nearly vanishes (+0.06), but the DiffBind-gained peaks still rise (+0.45)."

**Further rewordings, lower priority.**

- "Confirmed by three independent recomputations" → "reproduced by three separate implementations from the same tracks".
- "Control-defined classes account for 36–58% of it. The remainder comes from mutant-gained peaks entering the top percentile." → "Removing control-defined active, flank and other H2AK119ub-peak bins from the percentile calculation removes 36–58% of the offset. Removing DiffBind-gained peaks removes nearly all of it, but those peaks were called from the same libraries."
- "The script also differs from the Methods text." → "The script differs from the Methods. It has no local-maxima step, masks 158 intervals rather than 271 peaks, and chains runs from Ctrl1, so '<10%' describes only the final run."
- Defence-table blot row: keep "It also does not favour any particular normalization." If anything is added, use the red team's conditional with attribution: "'Total unchanged' corresponds to the depth scale only if background fractions are equal between genotypes (red team); one unquantified blot cannot resolve 17% either way." Do not restore the withdrawn "supports the depth scale".
- Defence-table DiffBind row: "−0.35 beyond the block" → "−0.35 beyond the average change of all unmarked chromatin".
- Lab-scale table, "Directions mostly survive." → "Directions mostly survive, but in every mark the lab scale shrinks the change at the mark's own strongest sites (H3K27ac at active sites −0.23 → −0.04; H3K27me3 at domains −0.25 → −0.04). It enlarges the change in the opposite compartment."
- Next test 1: add "The Methods reject spike-ins because neuronal nuclei are lost unevenly during the protocol; a per-nucleus ratio measurement (section 5) avoids that objection and should come first."
- Opening paragraph: move it under "Advice and process", fix "memory files unchanged", and define O1–O3 on first use.
- Strand assessment: mark "probably secondary to reduced progress of de novo methylation" as an untested conjecture.

## 5. The first experiment I would ask the lab for

**Quantify total H2AK119ub per H2A, and H3K27me3 per H3, in adult control and mutant cerebellar nuclei. Use targeted histone mass spectrometry, or a replicated quantitative immunoblot with a dilution series, taken from the same nuclei preparations used for CUT&RUN.**

Why this first:

- **Every class-level claim in findings 1, 3 and 5 is waiting on one number, the per-nucleus total.** Given the total, the depth-scale shares convert to per-nucleus estimates for each class, under the assumption of equal background fractions. That decides between the report's two scenarios: total up about 12% with non-gaining chromatin unchanged, or total constant with non-gaining chromatin down about 11%. It also decides whether an ESC-like rise is present; Fursova and Conway reported about 1.5–3 fold, which any method would detect.
- **It sidesteps the lab's stated objection to spike-ins.** The Methods reject spike-in CUT&RUN because neuronal nuclei lyse and aggregate unevenly over two days and spike-in ratios drift between batches. A ratio of modified to total histone measured in one extract does not depend on nuclei recovery. The report's own E. coli analysis shows how noisy recovery-based calibration is in these preparations: a same-date duplicate SD of 0.38 log2, and a detectable change of 27–49%.
- **It tests the Methods' own claim directly.** The manuscript defends the percentile scale partly with "total H2Aub unchanged" from a single unquantified blot. A quantified measurement either confirms or replaces that claim. If totals prove equal, the next question is whether background fractions are also equal (the red team's condition). That is what decides whether a scale on which mutant totals are 17% lower can be right.
- **The H3K27me3 measurement gives finding 3 an absolute meaning.** It shows whether the domain share loss is a per-nucleus loss or a dilution by gains elsewhere.

**Effect size it must resolve.** The discriminating contrast is a total change of 0 against about +12%. Separately, the percentile scale implies mutant totals 17% below controls, which is the claim the Methods make implicitly. Assume a between-animal CV of about 10% and a two-sample test at 80% power. Detecting 12% (1.2 SD) then needs roughly 11–12 animals per genotype, and 15–17% needs roughly 7–8. Ask the core facility for their CV on H2AK119ub/H2A before fixing n. A single blot, or three animals per genotype, will not settle it.

**What it cannot do.** It does not tell signal from background inside CUT&RUN libraries, and finding 3 for H2AK119ub turns on that. The natural second experiment is cheap: an IgG or no-antibody CUT&RUN from the same preparations. That would show whether the 49% of H2AK119ub reads in unmarked chromatin look like background. Spike-in CUT&RUN on counted nuclei comes after both. It should use replicate tubes per animal, and its design should answer the Methods' recovery objection explicitly.

## 6. Agreement with earlier reviews

The current report has absorbed most of the [fact-check](../opus_factcheck/README.md) corrections. Items still open from that check or from the [red team](../opus_redteam/README.md) are 13, 22, 23 and 27 above: the claim 2 caveats, the claim 3 density fraction and cross-mark tail, the quiet-gain warning, and the "memory files unchanged" wording. I did not recompute any estimate. Every number above is read from a table, a README or the code on disk, except the power figures in section 5. Those use the standard two-sample approximation n ≈ 2(1.96 + 0.84)² / d², which gives about 11 for d = 1.2 and about 7 for d = 1.5, rounded up for small samples. The two-to-three-fold comparisons in section 2 divide class means from the lab_trace table.
