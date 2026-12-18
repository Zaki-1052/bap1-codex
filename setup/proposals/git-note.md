<!-- research/setup/proposals/git-note.md -->
# Local Git access

The first Git add on 2026-12-18 failed with “fatal: Unable to create '/data2/codex/research/.git/index.lock': Read-only file system”. No lock file existed at inspection. The process ran as ubuntu and both research and its .git directory had mode 775, owned by ubuntu. The effective mount on the former was writable, with a separate read-only mount on the latter. See the [mount evidence](../../logs/git_mount.txt). File modes and stale locks are ruled out here.

Zara can add the one rule shown in [this proposed diff](enable-local-git.diff) under the existing filesystem table in the active dedicated configuration. The staged source file serves as the example. The proposal preserves the other restrictions. [Codex permissions](https://developers.openai.com/codex/permissions/) describes the workspace metadata protection and explicit overrides. The syntax parses and only that entry changes. Verify with a Git operation within this session after the profile is reloaded. No instance-level mount changes or permission changes are needed.
