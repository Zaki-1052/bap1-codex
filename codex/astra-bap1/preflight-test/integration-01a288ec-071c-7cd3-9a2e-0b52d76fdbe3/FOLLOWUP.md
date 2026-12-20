# Shell DNS and Slack follow-up

Session `01a288ec-071c-7cd3-9a2e-0b52d76fdbe3` on 2026-12-18 UTC. This updates the DNS diagnosis and Slack read status in [REPORT.md](REPORT.md).

## Shell resolution — FAILED

**The resolver symlink is broken inside the sandbox.** The system resolver sent DNS requests to a loopback address with no visible DNS listener. This explains the observed lookup failures and is consistent with both earlier CLI errors.

- [Path and lookup checks](dns-check.log) from [dns-check.py](dns-check.py) show that the directory entry `/etc/resolv.conf` exists and points to `../run/systemd/resolve/stub-resolv.conf`. Opening it returns ENOENT. The same error occurs on direct opens of both `stub-resolv.conf` and `resolv.conf` under `/run/systemd/resolve/`. Even `/run`, `/run/systemd` and `/run/systemd/resolve` are absent from this view. The root is tmpfs with a separate /etc mount. This supports the proposed profile omission. It does not establish whether the files exist on the host or which profile rule produced the mount layout.
- The hosts line in `/etc/nsswitch.conf` is `hosts: files mdns4_minimal [NOTFOUND=return] dns myhostname` (spacing normalized). Neither hostname has a literal hosts entry. For both pypi.org and api.anthropic.com, getent hosts and getent ahosts exited 2 with no output. Python 3.12.16 socket.getaddrinfo raised `[Errno -2] Name or service not known` for both.
- Filtered strace output for [pypi.org](dns-trace.log) and [api.anthropic.com](dns-sockets.log) shows the failed resolver file open followed by UDP connections to 127.0.0.1 port 53. The latter trace shows successful sends followed by POLLERR on both attempts. The only IPv4 UDP port 53 binding in /proc/net/udp was 127.0.0.53. No direct query was sent to that address by the test.
- The session declared network access enabled. Loopback, ens5 and an IPv4 default route were visible. No proxy environment variables, resolver overrides checked by the script or Codex network-disable environment flag were set. No socket permission denial appeared. A web proxy would not explain these direct libc lookups. The traces show a local failure before any observed upstream answer. Outbound filtering, the health of the visible stub and upstream DNS remain untested.

**Smallest recommended change.** On the host, verify that the symlink target exists and names the active stub. If so, grant the sandbox read-only visibility of `/run/systemd/resolve/stub-resolv.conf` with parent traversal. If the profile requires a directory mount, expose only `/run/systemd/resolve/` read-only. A directory mount also accommodates atomic file replacement. Leave DNS servers, network permissions and proxy settings unchanged. In a fresh sandbox check readability and both hostname lookups before retrying pip or Claude. No settings changed and neither earlier CLI test was repeated.

## Slack read access — PASS

Zara confirmed the expected profile-name difference and supplied the identifiers in this follow-up. The following evidence records metadata only.

| Read-only operation | Observation |
|---|---|
| slack_list_workspaces | Ferguson Lab, team T036JNVBWJW |
| slack_read_user_profile (current account) | Ferguson Lab, U09HUJEN1L1, zalibhai |
| slack_read_channel | D09HUJEU48H returned the designated parent 1797497802.011119 in a one-message timestamp window |
| slack_read_thread | Same channel and parent, ok true, two messages, has_more false |
| Reply verification | Reply 1797497931.881459 had thread_ts 1797497802.011119 and author U09HUJEN1L1, matching the authenticated account |

The designated conversation and prior reply are readable. Sending, two-way delivery and notifications remain untested. No messages or reactions were sent.
