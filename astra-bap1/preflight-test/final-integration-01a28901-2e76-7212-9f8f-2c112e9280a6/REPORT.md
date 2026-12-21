# Final supervised integration preflight

Session `01a28901-2e76-7212-9f8f-2c112e9280a6` ran only `setup/prompts/final-integration.md`. ASTRA_CONTEXT preflight and AGENTS.md were present. No research was launched.

| Check | Outcome | Evidence |
|---|---|---|
| DNS | PASS | [dns.log](dns.log) |
| Live pip | PASS | [pip.log](pip.log), [packaging.log](packaging.log) |
| Restricted Claude Code | FAIL | [CLI status](claude-auth-status.log), [invocation](claude-command.txt), [result](claude.json) |
| Slack send | BLOCKED | [Exclusive claim](../slack-final-attempt/session-id) and connector error below |
| Slack reply | UNTESTED | No new parent timestamp exists for a thread read. |

## Shell network

The sandbox opened `/etc/resolv.conf`, which resolves to `/run/systemd/resolve/stub-resolv.conf` with nameserver `127.0.0.53`. The private Astra Python resolved `pypi.org`, `files.pythonhosted.org` and `api.anthropic.com` via socket.getaddrinfo. The log lists the addresses for each.

The private Astra Python created a fresh venv here. Its pip downloaded the 66 kB wheel from the live PyPI index with `--no-cache-dir --index-url https://pypi.org/simple`. The install exited successfully. The import returned version 25.0 from `venv/lib/python3.12/site-packages/packaging/__init__.py`.

## Claude Code

The CLI listed the required flags and reported loggedIn true. The one restricted section 14 request for `claude-opus-5-5` failed with exit 1, `is_error=true`, `terminal_reason=api_error` and `modelUsage={}`. The result overrides the misleading `subtype=success`.

> Failed to authenticate. API Error: 401 OAuth access token has expired. Re-authenticate to continue.

Tools and MCP were disabled. No tool use was reported. Both server tool counters and input and output token counts were zero. No answer was returned, so the direct comparison could not be assessed. The responding model is unknown and there is no evidence of fallback. No retry.

## Slack

The workspace list identified Ferguson Lab `T036JNVBWJW`. The current-user profile identified `U09HUJEN1L1` (`zalibhai`). The prior thread in `D09HUJEU48H` had parent `1797497802.011119` and a distinct reply `1797497931.881459` by that same user in the same team. These timestamps refer only to the identity check.

Primary Astra exclusively created the claim directory and recorded the session ID before the single authorized top-level send attempt. The connector blocked it before dispatch.

> MCP tool call requires approval, but approval policy is never

This prevents unattended sending in this session. There was no new parent, reply timestamp or reply author to record. No polling, retry or reminder. The claim remains in place. Phone notifications were outside scope.

## Launch decisions

Claude Code requires reauthentication. Slack sending requires a permitted approval route or a decision to proceed without unattended Slack updates. Neither failure supplied a recovery time. If both integrations are launch requirements, defer launch until fresh authorized checks verify a real Claude response and two-way Slack delivery. A future send test would need separate authorization and a new attempt arrangement because the current claim is consumed. No permissions or authentication settings were changed.
