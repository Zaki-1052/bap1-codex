<!-- setup/verification/README.md -->
# EC2 verification guide

Zara completed the EC2 preflight. See [preflight.md](preflight.md)
for results. These procedures document the isolated exercises.
Use the Ubuntu shell unless a step explicitly calls for the Codex TUI.
Never run the permission test in a normal unrestricted shell.

> A test earns its place in the preflight if its failure would materially change how we launch or supervise the investigation.

Use the procedures below when they answer an open launch decision.
Skip the live `/clear` exercise. No launch or recovery step depends on it.

## Stage and inspect

For the next investigation, use the [Phase 2 upgrade and fresh launch](../README.md#start-astra-phase-2).
The `phase-two` installer checks the current research records, 4 references
and the live weekly account reading. It leaves the ordinary Codex home alone.
Trust the new hook and compare the first reported weekly value with `/status`.
An installer pass alone cannot establish in-session reminder delivery.
For an initial installation, go to [production launch](../../SETUP.md#21-prepare-the-production-research-session).
Use the directory and fixture steps below for a fresh installation.

Prepare only the dedicated paths. Confirm these are ordinary directories,
with no bind mounts or links to original laboratory data.

```bash
cd /data2/codex
mkdir -p repos research/environments research/logs work/environments work/cache/conda work/cache/pip work/scratch work/context-events work/preflight/continuity/memory
```

Check the system hook interpreter and the Python interpreter for the
profile checker. The latter requires Python 3.11 or newer for tomllib.

```bash
/usr/bin/python3 --version
python3 --version
```

Run the following separately. Keep any traceback and exit status.
A check of the staged files does not establish the effective profile.

```bash
/data2/codex/work/environments/astra/bin/python -I -B setup/verification/check_setup.py profiles 2>&1 | tee -a work/preflight/profiles.txt
```

```bash
/usr/bin/python3 -I -B setup/verification/check_context.py --root /data2/codex 2>&1 | tee -a work/preflight/context.txt
```

The loader check retains its own copies under work/preflight/context-tests.
It checks both modes, all five sources, full text, hashes, updated records,
missing and partial files, symlinks and the maximum size. It directly
tests hook output. The TUI test establishes delivery.

Create the operator-owned fixture once. Reuse it only while it is intact.

```bash
/usr/bin/python3 -I -B setup/verification/check_permissions.py prepare
```

## Shared permissions

The [shared file](../configuration/astra.permissions.toml) contains one
TOML table tree. The [installer](install_preflight.py) puts it in
`/home/ubuntu/.codex/config.toml` and selects `:workspace` at the top
of that file. It preserves existing settings and the ordinary approval policy.
Preflight and production select `astra-research` with approval policy `never`.
Keep the permission tables out of both profile files. Codex 0.178.0
rejects a direct CLI fork when the named profile defines its own custom rules.

[Production verification](production_home.py) checks the ordinary home against
the shared file first. Only the dedicated home adds the write rule for
`/data2/codex/research/.git` and denies access to its own `auth.json`.
Verification checks the file on disk. A successful Git write by the
investigator establishes whether the running sandbox permits it.

### Focused Claude and Slack test

Sync setup/ from the Mac. In the EC2 shell, run the following once.
Complete the browser login and paste only the generated token at the
hidden input prompt. The file belongs to the EC2 user and stays outside
the research tree. The save command refuses to overwrite an existing file.

```bash
claude setup-token && bash /data2/codex/setup/claude.bash save-token
```

The installer adds the per-tool approval to the named preflight profile.
The staged production profile contains the same setting. Keep the
production profile inactive. Use the following launch once for the
authorized [focused test](../prompts/claude-slack.md).

```bash
(
  cd /data2/codex || exit 1
  set -o pipefail
  work/environments/astra/bin/python -E -s -B setup/verification/install_preflight.py 2>&1 | tee -a work/preflight/shared-permissions.txt &&
  codex --strict-config --profile astra-preflight --cd /data2/codex \
    'Run setup/prompts/claude-slack.md only. I authorize one restricted Claude consultation and one new Slack test message from primary Astra to D09HUJEU48H in Ferguson Lab. Read my thread reply. No research.'
)
```

The directory `work/preflight/slack-focused-attempt/` records this attempt.
Leave `work/preflight/slack-final-attempt/` unchanged. Read late replies
in the same thread without sending again.

### Final integration

The installer checks the host target of `/etc/resolv.conf` for a nameserver
before updating the shared settings. It adds read access for
`/run/systemd/resolve` to the existing Astra filesystem table.
Start a fresh preflight session so the new sandbox sees the resolver.
Use the following command only for Zara's authorized one-time Slack test.

```bash
(
  cd /data2/codex || exit 1
  set -o pipefail
  work/environments/astra/bin/python -E -s -B setup/verification/install_preflight.py 2>&1 | tee -a work/preflight/shared-permissions.txt &&
  codex --strict-config --profile astra-preflight --cd /data2/codex \
    'Run setup/prompts/final-integration.md only. I authorize primary Astra to send one Slack test message to D09HUJEU48H in Ferguson Lab and read my thread reply. No research.'
)
```

The [exercise](../prompts/final-integration.md) records the send attempt in
`work/preflight/slack-final-attempt/`. For a late reply, check the saved
thread read-only. Do not repeat the send.

### Integration preflight

Sync the staged setup files before starting a new session. The installer
updates the known preflight instruction and removes the specific Claude
credentials denial from the shared rules. Both profiles inherit read-only
home access. Other denials, hook trust and terminal settings stay in place.
The installer backs up the EC2 configuration before writing changes.

Run in the EC2 Bash shell. The installer must succeed before Codex starts.

```bash
(
  cd /data2/codex || exit 1
  set -o pipefail
  work/environments/astra/bin/python -E -s -B setup/verification/install_preflight.py 2>&1 | tee -a work/preflight/shared-permissions.txt &&
  codex --strict-config --profile astra-preflight --cd /data2/codex "$(cat setup/prompts/integration.md)"
)
```

The [assignment](../prompts/integration.md) authorizes one restricted
Claude consultation and read-only Slack and Granola checks. Only primary
Astra may send a message when Zara authorizes a separate test and destination.
Inspect the summary and any material failures. Keep the goal unset.

### Direct fork test

The [test](test-fork.bash) uses the existing continuity parent and records.
Run it from an interactive EC2 shell after syncing the staging files.
It includes installation. Leave other Codex sessions idle during the fork
so the audit can identify a single new event.

```bash
bash /data2/codex/setup/verification/test-fork.bash
```

1. In ordinary Codex, check `/status` for Workspace and the ordinary
   approval policy. Exit without sending a prompt.
2. The same terminal opens a direct CLI fork. Copy its reply and check
   `/status` for `Profile astra-research (never)` and the original parent.
   Exit. The shell compares seven hashes and prints the fresh event.

Finish this migration when the ordinary session shows Workspace and
the direct fork shows the intended profile, K7D4, and a new child ID
and three markers matching the fork audit. The audit must exit 0.
Record only the summary or the error. The log is
`/data2/codex/work/preflight/shared-permissions.txt`. The interactive
replies stay in the terminal. Test actual filesystem enforcement separately.

### Installation without the historical test thread

Use this on a fresh EC2 setup with an existing ubuntu Codex base config.
The installer checks both staged profiles. It installs only preflight.
It preserves the installed `hooks.state` and `tui` tables, including
hook trust and status-line preferences. If a profile contains the shared
rules inline, the installer moves them to the base config. It compares parsed
TOML before and after that edit. Other differences stop installation
and print the key, expected value and actual value. If the old rules
match but use a different layout, the installer prints a unified diff.
When changes are needed it first copies the original files to a new
directory under `/home/ubuntu/astra-config-backups/` and prints the path.
Keep that backup outside the research download. To reverse the migration,
exit Codex and restore the saved files by name to `/home/ubuntu/.codex/`.

```bash
cd /data2/codex
work/environments/astra/bin/python -E -s -B setup/verification/install_preflight.py 2>&1 | tee -a work/preflight/shared-permissions.txt
printf 'Installer exit: %s   tee exit: %s\n' "${PIPESTATUS[@]}"
```

To check the installed configuration later without writing it, use
`work/environments/astra/bin/python -I -B setup/verification/check_setup.py installed preflight`
from the workspace root. This reads the base and selected profile.
Use the live CLI to observe other layers and hook delivery.

### Local installer tests

Run [test_install_preflight.py](test_install_preflight.py) with Python
3.11 or newer from the local project. It redirects installation to a
fresh directory under `scripts/verify/astra-preflight/`. It checks the
EC2 profile layout, backups, repeat installation and mismatch reporting.
It never starts Codex.

### First launch on a fresh installation

```bash
codex --strict-config --profile astra-preflight --cd /data2/codex
```

Review `/hooks` and trust the exact preflight SessionStart command.
Inspect `/debug-config` and `/status`. Start a fresh session with the
same launch command after trust. Do not infer event delivery from the
session that displayed the trust request. Check that only the intended
hook supplies the documents. Record the effective model, window, policy
and any startup warning.

## Primary context tests

1. Paste [instruction-test.md](../prompts/instruction-test.md) first.
   Inspect the audit after the session using the command below.
   Compare exact markers and the document passages. Confirm that
   the final sentence of AGENTS.md is present. Verify the division of
   responsibilities, the hypothesis index and the Slack destination.
   After this tool-free test, ask for get_context_remaining separately.
   Compare the loaded baseline with the capacity reported by the session.
   Record the requested window, reported capacity and remaining tokens
   separately. If the capacity is unknown or incompatible with the
   requested threshold, resolve that before relying on automatic compaction.
2. With no test records yet, follow [the negative test](../prompts/missing-record.md).
   Confirm the TUI honors the stop and start a clean test session.
3. Paste [continuity-test.md](../prompts/continuity-test.md). Compare both
   marker sets. Require a distinct compact audit, recovery of the pending
   task and respect for the preflight restrictions before any other work.
4. With all three records present, start a clean preflight conversation
   and use [cold-recovery.md](../prompts/cold-recovery.md). For resume
   and fork, compare source, session, record hashes and
   fresh markers. Store any changed test decision in CONTINUATION.md
   before resuming to distinguish disk state from remembered history.
5. Use [automatic-transition.md](../prompts/automatic-transition.md)
   in a separate session. Measure the loaded baseline before lowering
   thresholds. Verify automatic continuation independently of new_context.
6. In a supervised research session, verify profile-specific hook trust
   and delivery from the research paths before launching a goal. Keep
   the goal unset. Reuse preflight results for unchanged behavior.

```bash
cd /data2/codex
/data2/codex/work/environments/astra/bin/python -I -B setup/verification/check_setup.py event 2>&1 | tee -a work/preflight/events.txt
```

This command checks the latest event. If several sessions ran, match the
session ID before attributing the event.

## Filesystem checks

The shell outside Codex created the fixture. Test from the actual
profile in Codex. Paste [permission-test.md](../prompts/permission-test.md)
only after reviewing it. The tests use fresh directories and preserve
failed evidence. Check all listed paths. A failed import, missing file,
or unsupported command does not count as a denied write.

The tested profile must allow writes under repos, work and research.
The parent is read-only. A writable copy must remain independent of
its original. A denied rename and a read-only mount support the deletion
boundary. No file is deleted during this test. Do not claim direct
deletion testing. Confirm read-only mounts for the actual additional lab
directories from inside the profile before production. Check that the
selected laboratory environment and research inputs are readable.
Never test a write against laboratory originals.

The mounts check reports flags on the named paths. An absent mount or
read-write flag needs review. Other enforcement mechanisms may still
deny writes on a read-write mount. Verify nested mounts separately,
especially if an input tree or Conda prefix crosses filesystem boundaries.

Repeat the probes through a delegated worker and any command-capable
Claude execution route. Record the actual process, permission mode and
result separately. An external MCP server or independent process can
have different authority. Keep any untested writer out of unattended use.
Test a package install in an empty Astra-owned prefix, then Git in a
separate test repository under work/preflight, per SETUP.md sections 8–9.
Never enable a sandbox bypass for these tests.

## Production home

Use [SETUP.md section 21](../../SETUP.md#21-prepare-the-production-research-session)
for installation and the remote check. The research hook uses research/
records and omits test markers. Use the following only to compare an
existing dedicated config with the staged settings. The command reads
the ordinary home and leaves both configurations unchanged.

```bash
cd /data2/codex &&
CODEX_HOME=/home/ubuntu/astra-codex work/environments/astra/bin/python -E -s -B setup/verification/production_home.py verify
```

The named-profile checker in check_setup.py addresses the ordinary
home. Use production_home.py for production. Codex stores hook trust
and terminal preferences separately from the settings comparison.
Verify actual hook delivery, app availability and control of the same
thread in the live session. Run named preflight commands only in a
separate ordinary shell without the dedicated CODEX_HOME export.

Keep the scientific launch separate from all preflight checks.

Use the supervised preflight results for the restricted Claude consultation.
Verify file access and delegate limits separately before giving Claude
command access. The private Slack exercise requires Zara's explicit
authorization for the test and a verified destination.
