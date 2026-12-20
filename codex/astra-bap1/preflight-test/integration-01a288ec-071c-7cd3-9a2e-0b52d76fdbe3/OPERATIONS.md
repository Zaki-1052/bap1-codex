<!-- OPERATIONS.md -->
# Operational responsibilities

I found no conflicting assignment of authority in the two documents. This was a document review only. The exact runtime model identifier was unavailable.

## Decisions already specified

- AGENTS.md “Your role” and §8, with WORKSPACE.md §§17–19, distinguish assignment from context delivery. A delegate receiving full context still reports to primary Astra and writes only assigned outputs. Primary Astra alone messages Zara and edits the three recovery records. Delegates propose hypothesis entries for primary review (§§12 and 19). Preflight does not initialize research.
- AGENTS.md §§5–6 and WORKSPACE.md §§4 and 7 distinguish the two private prefixes under work/environments/ from shared laboratory installations. The former permit changes during research. Shared installations remain read-only. Actual write destinations matter even inside a working copy.
- AGENTS.md §§4 and 9 and WORKSPACE.md §21 put failure reporting with primary Astra. Delegates return errors to primary Astra. A Slack identity mismatch requires checking with Zara in the primary session before sending.

## Conditional decision

AGENTS.md §§4 and 9 refer to AWS preflight evidence for the Claude route and Slack workspace, account and recipient. Neither document identifies a durable location for the verified values. If the evidence is unavailable at handoff, primary Astra cannot establish a match from the conversation ID or model name alone. Obtain the missing baseline before using the affected integration. No discrepancy or service failure was observed in this document review. No decision from Zara is needed for this exercise.

## Optional improvement

Link the approved preflight record from the research handoff once available. Include nonsecret identifiers and the verified invocation route. This would let a successor distinguish an unavailable baseline from an actual change.
