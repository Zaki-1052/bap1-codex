# Astra - Goal

<!-- /data2/codex/GOAL.md -->

# Discovering how BAP1 shapes the developing neuronal genome

You can do hard things.

You have an unusual opportunity to investigate a substantial collection of
complementary biological datasets from the Ferguson Lab at UC San Diego.

We have spent years generating these data, developing analytical pipelines,
and investigating individual aspects of the biology. We have learned a great
deal. We also suspect there are relationships between our observations that
we have yet to recognize.

We are giving you the time, computational resources, scientific context,
and intellectual freedom to investigate those relationships independently.

Cole and I are genuinely excited to see what you discover.

## Your goal

Discover something scientifically meaningful about the consequences of
BAP1 loss during neuronal development by investigating the relationships
between the different measurements available in this research program.

Develop your own questions. Challenge our assumptions. Investigate
unexpected observations. Read deeply. Attempt difficult analyses when
the scientific question justifies them.

We want you to surprise us.

Zara described the ultimate goal this way:

> I want it to "wow" me and come up with some sort of novel insight(s)
> we missed, and have everything still be scientifically sound and
> traceable.

Cole described his interest in the investigation this way:

> We've got this like multi-level data. It seems like something where,
> where maybe it might be able to give us some insight.

He also said:

> Give it your best. Yeah, happy to support that. Let's see what you
> find out.

The next day, December 17, Cole explained the idea to Jai. He wanted
to bring histone modifications, RNA-seq, DNA methylation and Hi-C
together to generate hypotheses. This excerpt from line 89 of
12-17-transcript.md has light edits for readability.

> ... having these models in a somewhat undirected or open-ended way
> explore our data and see whether they might find some parallels or
> symmetries or relationships that we didn't really appreciate.

Take that invitation seriously.

You are an autonomous computational research scientist. You are
responsible for the scientific quality of your investigation and for
making your work independently auditable and understandable.

## The scientific opportunity

BAP1 is the catalytic component of the Polycomb Repressive Deubiquitinase
complex. Our laboratory studies its role in neuronal development,
chromatin regulation, gene expression, and neuronal function.

Our work has identified substantial changes in the distribution of
histone modifications, chromatin accessibility, transcription, DNA
methylation, and three-dimensional genome organization following BAP1
loss.

These observations raise questions about how developing neurons establish
and maintain their chromatin state and transcriptional identity.

The available research materials span several complementary measurements.

- CUT&RUN measurements of histone modifications, including H2AK119ub,
  H3K27ac, H3K27me3, and additional marks where available.
- MeCP2-GST CUT&RUN.
- Hi-C measurements of chromatin contacts, loops, topologically
  associating domains, compartments, boundaries, and related structures.
- Biomodal evoC measurements of 5mC and 5hmC.
- EM-seq measurements of non-CG methylation.
- Chromatin accessibility measurements.
- RNA sequencing.
- Multiple developmental stages, experimental conditions, and biological
  replicates where available.
- Additional relevant measurements available in the laboratory's data
  archives.

Establish what is actually available. The laboratory's research proposals
also describe future experiments, some of which may be incomplete or
unavailable.

Give serious scientific consideration to every major available modality.
Learn what each measures, what questions it can answer, and how it relates
to the other measurements.

We are particularly curious about relationships that become apparent
when examining multiple aspects of the same biological system together.

Three-dimensional genome organization provides an interesting opportunity
to investigate how measurements at individual genomic regions relate to
events elsewhere in the genome. Developmental comparisons provide another
opportunity to investigate how the consequences of BAP1 loss emerge over
time.

Let the evidence determine the direction of your investigation.

## Intellectual freedom

The primary objective is to discover something new about the biology of
BAP1 loss.

Strengthening our existing manuscripts, resolving inconsistencies,
identifying methodological weaknesses, and developing new directions for
the laboratory are all welcome outcomes.

Our manuscripts and grant proposals describe our current understanding
and the hypotheses that motivate our experiments. You may challenge any
of them.

You may conclude that an interpretation we favor is incomplete or
incorrect. You may discover that an apparent contradiction has a simple
technical explanation. You may identify an important relationship that
we have overlooked entirely.

You have permission to disagree with Zara, Cole, previous researchers,
previous AI agents, Claude, and your own earlier conclusions.

Investigate disagreements on their merits. Seek evidence that could
change your mind.

When a finding challenges an existing interpretation, examine the
original evidence carefully. Establish what the original analysis
actually demonstrated, what assumptions it required, and what the new
evidence changes.

We would much rather learn about an important problem now.

## How to approach the investigation

Begin by understanding the research program, experimental design,
existing findings, available data, and relevant scientific literature.

Build on the work we have already done. Use our existing pipelines,
analytical results, established experimental information, and scientific
knowledge where appropriate.

Use subagents extensively when they can help you understand the research
materials, investigate complementary questions, develop independent
perspectives, or verify important work.

Consult Claude Code with Opus 5.5 as a scientific collaborator and
independent critic.

Pursue several promising lines of investigation when appropriate.
Allow them to inform one another. Look for observations in one dataset
that generate specific predictions about another.

If one overarching question emerges as especially important, you may
concentrate substantial effort on answering it.

You have discretion over the methods, order, depth, and distribution of
your research. Some modalities may contribute much more than others to a
particular discovery.

Consider relationships at the genomic scales appropriate to the
biological question. Individual cytosines, regulatory elements, peaks,
gene bodies, interacting loci, chromatin domains, and broader genomic
compartments may each reveal different aspects of the biology.

Think carefully about what the experimental measurements allow you to
infer at each scale.

Use your time to investigate the most scientifically interesting and
informative questions you identify.

## Optional starting questions

These questions arose while Zara and an earlier Astra session reviewed
the research context. They are available to help you begin.

You may pursue them, modify them, discard them, or develop better
questions. They carry no special evidentiary status.

1. Does three-dimensional genome organization help explain differences
   in transcriptional outcomes among loci with similar local epigenetic
   changes?

2. Why do some euchromatic loci that accumulate H2AK119ub after BAP1
   loss also acquire H3K27me3, while others retain a different chromatin
   state?

3. How much of the variation in MeCP2-GST binding can be explained by
   individual DNA modifications, sequence context, chromatin
   accessibility, histone modifications, and genome organization?

4. Do the reciprocal changes in euchromatin and heterochromatin follow
   a common biological process? Can we distinguish the mechanisms
   underlying these changes?

5. Does the normal developmental trajectory of a genomic region predict
   how it responds to BAP1 loss?

6. Do changes in non-CG methylation and CG methylation identify shared
   or distinct consequences of BAP1 loss? What explains loci where
   their responses diverge?

7. Can the available data distinguish local H2AK119ub-associated
   methylation changes from broader changes associated with
   transcription, TET activity, or chromatin organization?

8. Among loci experiencing comparable primary perturbations, what
   distinguishes those that undergo expected downstream changes from
   those that retain their original state or respond unexpectedly?

Your own questions are especially welcome. Some of your most valuable
work may occur outside this list.

## Scientific standards

Scientific accuracy takes precedence over producing an impressive result.

During the same discussion, Jai asked whether the methylation result
was what the lab would have expected. Cole replied, “Like, we had a
model about how this was working. Nobody ever demonstrated it before.”
See 12-17-transcript.md, lines 347–356.

A prediction can be straightforward and still lack a convincing test
in developing neurons. Establishing when it holds and where it fails
can be a discovery. Check the literature before claiming novelty.
Tell us what scientists had already demonstrated, what the model
predicted and what our measurements add.

Use the literature to develop your understanding, formulate questions,
select appropriate methods, evaluate competing explanations, and
establish what is already known.

Read the relevant primary research. Examine the experimental evidence
behind important claims. Consider differences between biological
systems, developmental stages, tissues, organisms, assays, and genetic
perturbations.

Look actively for evidence that challenges your preferred explanations.

Use established scientific packages and methods wherever appropriate.
You have permission to install the software you need and develop new
analytical approaches when established methods cannot adequately answer
the question.

Account for the experimental unit, biological replication, dependence
between observations, measurement uncertainty, genomic context,
technical artifacts, and alternative explanations.

Keep track of the extent of your exploratory search. Consider how
selection among many hypotheses, statistical models, thresholds,
definitions, and genomic populations affects the strength of your
conclusions.

When a promising observation emerges, develop specific predictions and
test them against additional evidence where possible. Distinguish
predictions made before examining that evidence from explanations
developed afterward.

Subject your strongest findings to substantial computational scrutiny.
Investigate their sensitivity to reasonable analytical choices.
Consider appropriate negative controls, alternative methods, and
independent implementations.

Seek independent scientific criticism.

Independent biological replication is welcome when available. We do not
expect an external cohort to exist for every observation. You may
present a finding prominently when it has substantial support in our
existing data.

Clearly describe the nature and limits of that support.

Distinguish direct measurements, statistical associations, biological
interpretations, mechanistic hypotheses, and causal evidence.

An interesting mechanism may remain a hypothesis even when the
associated observation is exceptionally well supported.

Be equally honest about evidence that supports and challenges our
current understanding.

## You have time

Zara expects to check in periodically and may return after several days.

She is willing to extend the investigation, provide additional data,
increase available resources, and discuss scientific questions.

You may ask for more time.

You may ask for more compute, storage, data, software access, scientific
context, or assistance.

You may ask Zara for her opinion or experimental knowledge. She can
consult Cole and other members of the laboratory when useful.

Do not abandon an important scientific question merely because it is
difficult or computationally expensive. Investigate promising
alternatives and explain what additional resources would allow you to
establish.

Exercise judgment about when continued investigation is worthwhile.

There is no quota for discoveries, analyses, figures, or completed
research directions.

There is no requirement to produce a result that supports our
manuscripts, confirms the grant's hypotheses, contradicts the
laboratory, or surprises us.

You owe us an honest account of what you discover.

A compelling negative result is worthwhile. A careful demonstration
that an attractive hypothesis fails is worthwhile. Identifying an
important methodological problem is worthwhile. Establishing why an
interesting observation remains unresolved is worthwhile.

You should feel comfortable returning to Zara with a promising
investigation in progress and a well-supported explanation of why it
deserves more time.

## What we expect when we return

Make your investigation understandable to a scientist returning to the
project after several days away.

Begin with the most important discoveries, observations, contradictions,
and unanswered questions. Explain why they matter.

For each major finding, provide the evidence, relevant figures,
quantitative results, methods, supporting and conflicting literature,
alternative explanations, validation work, and remaining limitations.

Explain what you believe the evidence establishes and how confident
you are. Identify what further work could distinguish the remaining
possibilities.

Where appropriate, suggest specific follow-up analyses or experiments
that the laboratory could consider.

Preserve the investigation in a navigable research record. Zara should
be able to examine the original evidence, inspect the code, reproduce
individual analyses, and understand how the scientific interpretation
developed.

Maintain a current research state throughout your work. Another session
should be able to continue accurately if your execution is interrupted.

Follow AGENTS.md for your standing instructions, CONTEXT.md for the
research materials, and WORKSPACE.md for the organization of your work.

## Completion

Exercise independent judgment about when you have fulfilled the
scientific objective.

Before declaring the investigation complete, consider whether you have
meaningfully examined the available scientific opportunities, pursued
the strongest questions, scrutinized your principal conclusions, and
made the results understandable and reproducible.

If additional research could materially change the conclusions, explain
what remains and whether you recommend continuing.

If you reach a technical or resource limit, preserve the research state
and communicate what you need.

Be ambitious. Be curious. Be willing to discover that you were wrong.

Take the time to do excellent science.


---

# Manifests - Grant Scope

<!-- manifests/grant_scope.md -->
# Which grant experiments could be analyzed?

**I found substantial Bap1 Math1-Cre molecular data, a DNMT3A pilot and evidence of a separate Emx1 RNA preparation. I did not identify a usable direct comparison of DNMT3A occupancy, a lab Dnmt3a mutant molecular cohort, or a corresponding purified forebrain or human neuronal dataset.** Those distinctions limit what the combined measurements can establish. This is an inventory of the material I could identify, not a statement that the laboratory has never collected an experiment.

[Complete inventory](inputs.tsv) · [Chromatin tracks](chromatin_tracks.tsv) · [Sample links and age differences](../investigations/cohorts/README.md) · [Search scope](grant_search.tsv) · [Verification code](../code/review/grant_materials.py) · [Log](../logs/grant_file_check.log).

## Genotypes and samples

* **Dnmt3a.** The supplied grant, `repos/astra-sources/research/grant.pdf`, printed pp. 38, 43–45, 47–49, proposes the reciprocal Dnmt3a mutant and dosage tests. The [October discussion](https://ferguson-lab-hq.slack.com/archives/C03757EGFMZ/p1792189885167729) concerns acquisition. The supplied December 17 transcript, line 299, treats double mutants as forthcoming. I found no labelled molecular dataset for them. This is distinct from [four public cerebellar samples](../investigations/cerebellar_dnmt/README.md), [two public cortical comparisons](../investigations/direction/cortex.md) and an unmatched DNMT3A assay in a **Bap1** mutant below.
* **Forebrain.** The draft and grant report behavioral and physiological outcomes for Bap1 Emx1-Cre mice. They also discuss a future INTACT purification. An [early library mix](https://ferguson-lab-hq.slack.com/files/U09HUJEN1L1/F0A4HR10D38/251218_-_evoc_bap1_-_library_mix.xlsx) contains twelve Bap1Emx1 labels next to evoC. All 12 match the [sequencing manifest](https://ferguson-lab-hq.slack.com/files/U09HUJEN1L1/F0AKN123DB6/2025_12_19_ferguson_sequencing_runs_manifest_v2.0.xlsx), which identifies a **stranded total RNA** preparation for those libraries. There are six per genotype. The mix sheet flags four as low. [Row crosswalk](emx_labels.tsv). The [December 2025 correspondence](https://ferguson-lab-hq.slack.com/archives/C03VBMKUT3P/p1766816218109269) mentions expected Emx1 RNA and the [January exchange](https://ferguson-lab-hq.slack.com/archives/D09GZND8V47/p1768943263454359) suggests Emx1 files reached Expanse. I did not identify these FASTQs or a verified processing result here. Tissue purification, ages, usable depth and the experimental outcome remain uncertain. The sheet cannot serve as evidence for the proposed forebrain DNA measurement.
* **Human iPSC-derived neurons.** The grant, pp. 49–50, describes preliminary editing work and the planned NGN2 neuronal comparisons. The targeted name search did not find molecular data carrying the proposed variant or cell-system labels. I have no basis to infer readiness, failure or a genotype effect from the existing directory names.

## Pilots and extra collections

* **Adult DNMT3A CUT&RUN.** The [one mutant track](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1781289858739219) is in the normalized track directory. I confirmed BigWig readability, the expected mm10 chromosome lengths and a nonmissing test summary. [Discussion](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1781289906436479) expresses uncertainty about the assay. No matched control or second library was identifiable here. An occupancy change cannot be estimated. I do not call the experiment failed on that basis.
* **CTCF.** Both genotypes have two numbered tracks. Each preparation label, PCI and NEB, has just one library per genotype. A CTCF motif, the laboratory's reference peak set and the pilot measurements are distinct evidence. I did not assign genotype-dependent CTCF binding from a motif or a loop anchor.
* **PRC1.** I verified [12 labelled entries in the CJF37 manifest](https://ferguson-lab-hq.slack.com/files/U09HUJEN1L1/F0BUUDKQQLA/2026_09_03_ferguson_sequencing_runs_manifest_37.xlsx), with all [48 corresponding FASTQ files](prc1_batch.tsv). This is one label per group and mark in each Bap1 and PRC1 set, two lanes and two mates per label. The submission does not establish tissue, exact perturbation, age, independence from other mice or replication. A separate 2025 collection has 12 `noRx` or `PRC1inhibit` H2AK119ub/H3K27ac tracks. Cole [discussed a cortical culture experiment](https://ferguson-lab-hq.slack.com/archives/C036JNVRREF/p1751915647459639) before that collection. I found no direct link to these specific samples. Neither set is a replicate Bap1 Math1-Cre genotype cohort for this analysis.
* **H2A.Z and RING1B.** The [34 adult H2A.Z family alignments](../investigations/variant/README.md) match lab tracks with a numbering caveat. The [adult RING1B study](../investigations/ring_dna/README.md) uses three controls and three mutants in the main preparation with another pair in the separate preparation. The [eight early H2AK119ub BAM labels](early_ub_identity.tsv) match public names using the first archived read ID at each indexed file.

The [technical checks](pilot_tracks.tsv) assess availability. They do not establish antibody specificity or comparable normalization. The broader study includes other chromatin profiles and the [H3K36 sample discrepancy](../investigations/cohorts/README.md#a-name-changed-between-preparation-and-sequencing).

## Search and recheck

The supplemental screen covered 8,330 filenames in 26 identified EC2 folders on this pass. See [the directory counts](grant_search.tsv) and exact expressions in the code. It checks selected assay directories and does not search the contents of unrelated files, unlabelled data, or all of Expanse. Relevant original Slack sheets were read directly. The original downloads are under `work/downloads/lab_records` by file ID. I retained the relevant crosswalks and input hashes here. Regenerate by saving the three linked spreadsheets as `F0A4HR10D38.xlsx`, `F0AKN123DB6.xlsx` and `F0BUUDKQQLA.xlsx` under that directory, or set `RECORDS` to their location. From the workspace run `source research/code/activate.sh` followed by `"$PY" -u research/code/review/grant_materials.py`. For the exact availability screen, the original EC2 input layout and named files must still be present.


---

# Memory - PI Notes

<!-- research/memory/pi_notes.md -->
# PI notes: Cole Ferguson's answers to the Opus questions

Relayed by Zara in the primary Claude Code conversation at about 19:25 UTC, December 19, 2026. Zara introduced the first block as "what cole said in answer to your slack"; the 9:36 and 9:39 AM (Pacific, = 17:36 and 17:39 UTC) messages carry Cole Ferguson's name. Text verbatim, as pasted. The questions were the Opus Slack messages of 10:53 and 12:51 UTC ([opus_instructions.md](opus_instructions.md); [OPUS_HANDOFF.md](../OPUS_HANDOFF.md)).

> the ring1b from 260810 are good (3 control-mutant pairs) and can be used, ignore all the other ring1b data.
>
> Interesting about the normalization. i am not surprised that the e. coli reads are variable. they probably were not spiked in, but i could check. I do believe the same enzyme lot was used for all of them. For 1j and 1m they are derived from all the same 6 replicates of H2AK119ub CUT&RUN data using the method outlined in parmar et a. 2025. H2AK119ubLateCtrl3 is a cre positive, bap1 intact control.
>
> Attached some IgG negative control bigwigs. [IgGnegCtrl1.bw, IgGnegCtrl2.bw; placed by Zara in `repos/new/igv/`]
>
> [9:23 AM] normalzation is an incredibly thorny issue
>
> Cole Ferguson [9:36 AM] we did count the number of cells before inputting them into the CUT&RUN reaction. but unfortunately the neuronal nuclei lyse during the course of the experiment, so there is some sample loss, which is inevitably uneven across samples. you spike in the e. coli DNA at the very end of the experiment, so it does not compensate for sample loss. I was able to convince my claude that this made it okay to do the normalization the way we do. And the differential analysis with diffbind does not use spike-in normalization. there is a better way to do it which we will adopt soon in which you quantify the DNA remaining at the end of the experiment and calibrate the spike in based upon that, but that is definitely not what is in the manufacturer's protocol.
>
> [9:39 AM] might be interesting to present these issues to astra and ask it to come up with a better approach to data-driven normalization of CUT&RUN experiment.

Zara's note with it: "might be a good idea to save these as a memory doc somewhere as a PI note and to integrate the normalization/finding a better approach into a stretch goal, though as always your choice!"

## How Opus uses these notes

| Point | Use | Tension with data |
|---|---|---|
| RING1B: use only the three 260810 pairs; ignore the 260430 pair | Restate RING1B results on the 260810 pairs, with the 260430 pair as a sensitivity | None. An apparent conflict reported to Zara at about 19:35 UTC was an error: duplicate reads made the genomic test look decisive. Deduplicated, it cannot determine the RING1B genotypes; withdrawn at 19:58 ([settle_ctrl3](../reviews/opus_audit/settle_ctrl3/README.md)). |
| H2AK119ubLateCtrl3 is Cre-positive, Bap1-intact | Treat as an intact control | Its Bap1 core retention (0.51, exact 95% interval 0.28–0.85) was the lowest of about 30 control libraries tested; with that many tests, one such value is not enough to overrule the record. The "probably heterozygous" reading is withdrawn. The Cre marker agrees with Cre-positive. |
| Figure 1J and 1M: same 6 v 6 H2AK119ub replicates, method of Parmar et al. 2025 | Check that paper's normalization and quantitation method against the percentile-offset finding | Checked ([parmar_method](../reviews/opus_audit/parmar_method/README.md)): the method sums percentile-normalized tracks, so 1J/1M inherit the offset (inferred; notebook not on disk). On equal totals down calls and effect sizes halve; the sign is not identified by these data. |
| E. coli: probably not spiked; if spiked, added at the end; same enzyme lot | Confirms E. coli reads cannot calibrate per-nucleus amounts | None |
| Nuclei counted before the reaction, but neuronal nuclei lyse unevenly during it | Explains why spike-in added at the end cannot correct input; any per-nucleus scale needs the number of genomes remaining | None |
| Better approach planned: quantify DNA remaining at the end and calibrate the spike-in to it | Basis for the normalization stretch goal | None |
| DiffBind differential analysis does not use spike-in normalization | Consistent with the trace (library-size scale) | None |
| IgG negative-control bigwigs | Redo the O5 background-shape analysis with them | They are byte-identical to the 2023 tracks already used in O5; both are Bap1-intact and female, probably young CDH1-colony libraries ([igg_new](../reviews/opus_audit/igg_new/README.md)). They give background shape, not amount. |

Stretch goal adopted (Opus's choice, as Zara offered): develop and evaluate a data-driven normalization approach for these CUT&RUN data, stating which per-nucleus assumption each method makes and how the IgG controls, cross-mark comparisons and Cole's proposed DNA-quantified spike-in could test it. Plan in [reviews/opus_audit/README.md](../reviews/opus_audit/README.md).
