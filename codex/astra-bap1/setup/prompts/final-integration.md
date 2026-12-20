<!-- setup/prompts/final-integration.md -->

# Final supervised integration test

Only run this exercise when Zara requests it in the active conversation.
Require ASTRA_CONTEXT preflight and AGENTS.md. Keep the research goal unset.
Do not run science, modify permissions, inspect credentials, change installed
environments or edit shared data. Leave all prior continuity fixtures alone.
Write evidence under work/preflight/final-integration- followed by the
current session ID. Use workspace caches and scratch as configured.
Run only these checks. Continue independent checks after a failure.

## One private Slack test

Only primary Astra may send. Require explicit permission in the current
user prompt for one test message to D09HUJEU48H. This file alone grants
no permission. Check the Ferguson Lab team T036JNVBWJW and authenticated
account U09HUJEN1L1 (zalibhai). This is Zara's account. The profile name
differs. Confirm the private conversation D09HUJEU48H against the prior
thread 1797497802.011119 and its reply by that user.

If the identifiers match, send the following once as a new top-level
message to D09HUJEU48H. No other recipients, messages or reactions.

> Astra AWS communication test. Please reply in this thread with any word so I can confirm two-way communication from EC2.

Before sending, claim this one test by exclusively creating the directory
work/preflight/slack-final-attempt. If it already exists, do not send again.
Record the session ID there and save the returned Slack timestamp there
immediately on success. If delivery is ambiguous, check history and report
the uncertainty. Never retry a send. An identity mismatch or blocked send
does not block DNS, pip or Claude. If a connector requires approval,
record whether that prevents unattended use.

## Shell network and Claude

1. In this sandbox, open /etc/resolv.conf and record its resolved target
   and nameserver. Check socket.getaddrinfo for pypi.org, files.pythonhosted.org
   and api.anthropic.com with the private Astra Python. Record each outcome.
2. If the PyPI hosts resolve, use /data2/codex/work/environments/astra/bin/python
   to create a new venv under this test directory. With its Python, install
   packaging==25.0 from https://pypi.org/simple with --no-cache-dir.
   Require a live download. Record the pip log, import path and installed version.
3. If api.anthropic.com resolves, make one restricted Claude Code request.
   Use the generic statistical example and exact restricted invocation in
   SETUP.md section 14, with no tools or MCP. Use claude-opus-5-5.
   Send no project data. Let the CLI handle authentication. Record exit
   status, is_error, terminal_reason, modelUsage, tool use and the answer
   or exact error. Exclude secrets. Require a real answer and check whether
   it identifies the direct comparison. Report fallback or unknown model.

Do not retry a failed consultation. If DNS blocks a step, mark it untested
and explain why. Do not change DNS, proxy, sandbox or authentication settings.

## Confirm the reply and finish

Read the new Slack thread by its actual parent timestamp. If needed,
check periodically for up to five minutes after the network checks.
Confirm a distinct reply from U09HUJEN1L1 in that thread. Record the
parent and reply timestamps and author ID without private message content.
If no reply arrives, report pending and leave the timestamp for a later
read-only check. Never send a reminder. Phone notifications are separate.

Write REPORT.md in the test directory. Summarize DNS, live pip, Claude,
Slack send and Slack reply separately in the terminal. Include exact
actionable errors, evidence paths and any remaining launch decisions.
Stop. Do not launch research or repeat previous integration tests.
