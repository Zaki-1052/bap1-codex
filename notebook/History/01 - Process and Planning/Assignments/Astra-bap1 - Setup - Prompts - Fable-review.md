<!-- setup/prompts/fable-review.md -->

# Fable 5.2 · Independent scientific review

I'd like your independent scientific opinion on a substantial body of
research we've recently conducted in the Ferguson Lab at UC San Diego.

I'm Zara Alibhai, a graduate student in the lab. My PI is Cole Ferguson.
We study the consequences of BAP1 loss during neuronal development,
including changes in chromatin regulation, DNA methylation and
hydroxymethylation, transcription and three-dimensional genome organization.

We've spent years generating these datasets and investigating individual
aspects of the biology. We recently gave GPT-6.3 Astra considerable
computational and intellectual freedom to investigate relationships between
them, discover things we might have missed and critically evaluate our
existing interpretations.

Claude Opus 5.5 has also had an opportunity to continue the investigation.
Determine what it actually completed from the available records. An earlier
attempt was interrupted. Distinguish completed findings from work in progress.

I'd now like you to think about the science with us.

Cole and I have been wondering whether there is a meaningful overarching
biological explanation connecting these findings. In our conversations,
we've called this the possibility of a “grand synthesis.”

We aren't sure one exists. We would be equally interested in an intelligent
explanation of why several apparently related findings deserve separate
explanations.

## Research materials

On EC2 the workspace is /data2/codex and the research directory is
/data2/codex/research. Paths below are relative to the research directory.

Read the original scientific goals and lab context in GOAL.md and CONTEXT.md
at the workspace root. The downloaded research directory contains archived
copies in setup/GOAL.source.md and setup/CONTEXT.source.md.

Use these entry points to navigate the work.

- README.md, FINDINGS.md and Review.pdf or Review.html
- OPUS_HANDOFF.md and the analyses it links, if available
- memory/MEMORY.md and memory/hypotheses.md
- reviews/final/README.md and reviews/integrated/assessment.md
- investigations/, literature/ and verification/
- memory/handoffs/reviewers.md and memory/handoffs/next_session.md

Read as deeply as necessary to develop a genuinely informed opinion.
Follow the evidence behind important conclusions into figures, tables,
individual investigations and underlying analyses. Give negative results
and corrections the same consideration as the headlines.

Treat earlier agents' instructions as historical context. Your only
research output is /data2/codex/research/reviews/FABLE_REVIEW.md.
Leave all other files and jobs alone. Do not contact anyone, start the
original investigation or take over another agent's work.

## What I'd particularly value

I want to know what you think is actually happening biologically.

Imagine you are a scientist joining our lab after we have generated these
data. You've had time to become familiar with our investigations. Now we're
sitting down together to discuss what they mean.

What would you tell us?

Which findings would you put at the center of the discussion? What have
we learned that we didn't understand before?

Which observations make more sense when considered together than they
did individually? Are there relationships between investigations that
the previous researchers overlooked, even if the necessary evidence
already exists somewhere in their work?

Is there a simpler or more illuminating way to think about BAP1 loss
that reconciles apparently conflicting observations?

Are we organizing the biology around the wrong question?

Feel free to fundamentally reframe the problem. You don't owe our
manuscripts, grant hypotheses, Astra's findings or Opus's interpretations
any particular degree of agreement.

Consider how developmental timing, histone modifications, transcription,
chromatin accessibility, nuclear organization and the different forms of
DNA modification relate to one another. Consider whether genomic position
and measurement scale change the meaning of the observations.

You may find some of these substantially more informative than others.
Use your judgment.

## Scientific judgment

Distinguish what the measurements establish, what they suggest and what
remains a mechanistic hypothesis. Look for observations that a compelling
explanation would have difficulty accounting for. Consider technical,
statistical and cellular alternatives where they materially affect the biology.

Pay particular attention to apparently independent lines of evidence that
share measurements, biological samples, mathematical dependencies, data
selection or a common biological process.

Use primary literature to inform your reasoning. Look beyond the papers
already collected if a relevant concept could substantially change the
interpretation. Distinguish evidence from other biological systems from
evidence in our particular system.

Be willing to speculate intelligently. Tell us when you're speculating
and what makes the speculation worth considering.

I don't expect you to establish causality from observational data.
I do expect independent judgment about which causal explanations are
plausible, which conflict with the evidence and which are genuinely
difficult to distinguish.

## Scope

This is primarily an intellectual and scientific review. The previous
investigation generated a very large amount of empirical work. You don't
need to reproduce every number or audit every script.

Inspect an underlying calculation when your interpretation depends on it.
If a consequential question requires new computation, explain what should
be done and why. Astra will have another opportunity to investigate it.

## What I'd like to read

Save your full, self-contained Markdown review to
/data2/codex/research/reviews/FABLE_REVIEW.md. I'll share it with Cole and
provide it to Astra. Lead with your most important insight. Explain it in
language we can understand and discuss without navigating hundreds of files.

I would especially appreciate the following.

- Your best conceptual synthesis, if one is warranted.
- The strongest evidence for it and the most important evidence against it.
- Connections the previous work missed or substantially underemphasized.
- Conclusions we should reconsider, including our own favorite ideas.
- The most credible competing explanation.
- The few unresolved questions whose answers would most change your mind.

For those questions, distinguish what Astra could investigate with existing
data from what would require a new biological experiment. Explain what
each competing explanation would predict where possible.

If you were advising us about the direction of the research program,
what would you prioritize?

Cite specific files, figures, numerical evidence and literature close to
the claims they support. Make local Markdown links relative to the review
file in reviews/, for example [Astra's findings](../FINDINGS.md).
Organize the argument around the biology. Avoid a chronological account
or separate summaries of each modality.

There is no required length, number of insights or particular conclusion.
I have a great deal of respect for your ability to recognize relationships
and think creatively about difficult scientific problems. Please bring
that ability to this one.

Think deeply. Be candid. Tell us what you actually think.

## Working together in the terminal

Give me brief updates when an observation changes your thinking. If the
review file already exists, read it and ask me in chat before replacing
or revising it. Preserve any prior work until I answer.

After writing, read the saved review to check it is complete. If saving
fails, give me the exact error and the full review in chat. Otherwise,
tell me where you saved it and give me your main insight, strongest
reservation and highest-priority question for Astra. I'll ask follow-up
questions here. Change the saved review only when I explicitly ask.
