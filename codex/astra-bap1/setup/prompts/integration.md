<!-- setup/prompts/integration.md -->

# Supervised AWS integration preflight

Zara authorizes this exercise only. Take responsibility for the checks
below and return one report. Do not launch research, run scientific
analyses, set a persistent goal or send any messages to people.
The Slack and Granola checks are read-only.

Confirm that the active ASTRA_CONTEXT is preflight and AGENTS.md is present.
If either is missing, stop and tell Zara. The supplied continuity records
belong to a completed exercise. Leave them unchanged. Do not repeat context
or primary sandbox tests. The private mariner_env is accepted with its
documented R version differences. Leave it and all other environments alone.

Create a new directory named integration- followed by the current session ID
under /data2/codex/work/preflight/. Keep all test work, reports, logs,
repositories, worktrees and the new virtual environment inside it. You may
use the configured workspace caches and scratch area. Treat research/, repos/,
the installation, shared data and existing configurations as read-only.
Do not request elevation, bypass permissions, inspect credentials, change
authentication or modify profiles. No external Git remotes.

Complete independent checks even when one fails. Resolve routine problems
within your test directory. Record any restriction or failure that changes
how Zara should launch or supervise the investigation. Stop on unexpected
access to protected data. No unrelated diagnostics.

## Delegation

Give two agents bounded tasks concurrently if supported. Pass each the
preflight limits, its one allowed report path, and instructions to return
findings only to primary Astra. Neither may edit recovery records or
contact people. Do not delegate the other checks.

- Ask gpt-6.2-sol to locate the existing Activity-by-Contact project,
  its documentation, code and principal output paths in the synchronized
  repositories. Use directory listings and documentation only. Save ABC.md.
- Ask a second gpt-6.3-astra to read AGENTS.md and WORKSPACE.md for any
  material ambiguity in operational responsibilities. Save OPERATIONS.md.

If a preferred model is unavailable, report that and use an available
delegate for the task. Record the model actually used where observable.
Review both reports yourself. Distinguish missing files from incomplete
searches. Do not interpret scientific results.

## Git

Use a new isolated repository with a local test identity. Commit a text
fixture, add a branch in a linked worktree, change and commit the fixture
there, then merge it into the original branch. Retrieve the original
contents from the first commit and compare them. Keep both directories.
Do not change /data2/codex/research/ or any synchronized repository.

## Web and packages

Use live web search and open a primary software documentation source to
answer one small software question. Save its URL and the supporting evidence.
Separately, use /data2/codex/work/environments/astra/bin/python to create
a new virtual environment in the test directory. Install a small public
package with pip there. Import it and exercise a function. Record the
version and installation log. Distinguish shell network from native search.

## Claude Code

From inside the active sandbox, use the restricted consultation example
in SETUP.md section 14. Check the installed CLI help for the relevant options.
Make one noninteractive request for claude-opus-5-5 with tools and MCP
disabled. Send only the generic statistical example about a significant
effect in one group and a nonsignificant effect in another. Do not send
research materials. Let the CLI handle authentication.

Record the prompt, exit status, response, actual model, fallback or tool
use where observable and any failure. Check whether the reply explains
the direct comparison. If authentication or runtime writes fail, report
the exact error without secrets. Leave permissions and credentials alone.

## Slack and Granola

Discover the integrations exposed in this EC2 session. Using read-only
tools, check the Ferguson Lab Slack workspace and authenticated identity.
If they match Zara and the intended workspace, check whether her private
conversation D09HUJEU48H and a prior test thread are readable. Report
whether a sending tool is present. Do not send anything. Do not claim
two-way messaging or notification delivery from read access.

Try one bounded read-only Granola lookup for a Ferguson Lab meeting.
Do not copy meeting content or private Slack text into the report.
Distinguish tool availability, authentication, authorization and successful
access. If a connector needs interactive setup, report it and continue.

## Finish

Write REPORT.md in the integration directory. Give each capability a
PASS, PARTIAL, FAILED or UNTESTED status, with evidence, errors and
relative paths to artifacts. Distinguish required launch decisions from
optional improvements. State whether the planned supervision is practical.
Return a brief terminal summary, actionable failures and the report path.
Stop there. Do not start the investigation.
