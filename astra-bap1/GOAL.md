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
