<!-- setup/prompts/claude-slack.md -->

# Focused EC2 preflight

Run only when Zara requests this exercise. Check that ASTRA_CONTEXT is
preflight and AGENTS.md is present. Leave the goal unset. No research,
changes to profiles or credentials, or other tests. Ignore the completed
continuity exercises. Keep evidence in a new directory under work/preflight/
named claude-slack- followed by this session ID. Complete both checks
independently. Do not delegate or request elevated access.

## One Slack message

Only primary Astra may send. Require explicit authorization in the active
user request for one new test message to D09HUJEU48H. This file alone
grants no permission. Verify Ferguson Lab team T036JNVBWJW and user
U09HUJEN1L1 (zalibhai). Confirm the private conversation D09HUJEU48H
against the prior test thread 1797497802.011119. Use the IDs despite the
known difference in profile name. Stop the Slack check on any mismatch.

The previous attempt was blocked before dispatch. Leave its marker alone.
Claim this new attempt by creating work/preflight/slack-focused-attempt
with exclusive mkdir. If it already exists, do not send. Otherwise record
the session ID there. Use slack_send_message exactly once to send this
top-level message to D09HUJEU48H and nowhere else.

> Astra EC2 test. Please reply in this thread with any word so I can confirm two-way Slack access.

Save the returned parent timestamp in the claim directory. If the result is
ambiguous, check history without resending. No other messages or reactions.
Report the exact connector error if blocked. Continue to Claude either way.

## One restricted Claude consultation

Use the following command from /data2/codex. The launcher supplies the
dedicated token to Claude Code. Do not open the token file, inspect the
environment, enable tracing or run login commands.

```bash
bash /data2/codex/setup/claude.bash --safe-mode --print \
  --model claude-opus-5-5 --tools "" --strict-mcp-config \
  --disallowedTools "mcp__*" --no-session-persistence --output-format json \
  "An investigator finds a significant effect in group A and a nonsignificant effect in group B. Does that establish a difference between groups? Explain the direct comparison in 100 words or fewer. Do not use tools."
```

Run once. Record exit status, is_error, terminal_reason, actual modelUsage
keys, tool activity and answer or error. Do not save credentials. Check
for an actual comparison of the effects. A login flag alone cannot pass.
Report any fallback or unconfirmed model. Do not retry a failed call.

## Confirm and report

If sent, check the new Slack thread for a distinct reply by U09HUJEN1L1.
Wait up to five minutes after the consultation. Record timestamps and
author ID without private reply text. If still pending, retain the parent
timestamp for a later read. Never send a reminder.

Write REPORT.md in this session's evidence directory. Return only the
Claude, Slack send and Slack reply outcomes, any actionable errors, and
the report path. Stop without starting the investigation.
