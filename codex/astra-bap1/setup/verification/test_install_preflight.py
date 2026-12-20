# setup/verification/test_install_preflight.py
"""Exercise the installer against isolated copies of the EC2 configuration."""
import os
from pathlib import Path
import unittest
from unittest.mock import patch
from uuid import uuid4

import check_context
import check_setup as checks
import install_preflight as installer


PROJECT = Path(__file__).resolve().parents[2]
STAGED = PROJECT / "setup/configuration"
TRUST = b'''[hooks.state]

[hooks.state."/home/ubuntu/.codex/astra-preflight.config.toml:session_start:0:0"]
trusted_hash = "sha256:bada4a5fb6de8032bee5138cb2812a37084ef9966f1f6e1ae91b184ab9a80f3c"
'''
TUI = b'''[tui]
status_line = ["model-with-reasoning", "current-dir", "thread-name", "project-name", "hostname", "context-remaining", "weekly-limit", "context-window-size", "used-tokens"]
status_line_use_colors = true
'''
RUN = PROJECT.parent / "scripts/verify/astra-preflight" / uuid4().hex


class MigrationTest(unittest.TestCase):
    def setUp(self):
        home = RUN / self._testMethodName / "codex-home"
        home.mkdir(parents=True)
        self.base = home / "config.toml"
        self.profile = home / "astra-preflight.config.toml"
        self.backups = home.parent / "astra-config-backups"
        self.base.write_bytes(b'# Keep this comment\n[tui]\nstatus_line_use_colors = false\n')
        paths = dict(HOME=home, BASE=self.base, PREFLIGHT=self.profile,
                     SHARED=STAGED / "astra.permissions.toml",
                     PROFILES={"preflight": (STAGED / "astra.preflight.toml", self.profile),
                               "research": (STAGED / "astra.candidate.toml", home / "astra.config.toml")})
        self.enterContext(patch.dict(os.environ, CODEX_HOME=str(home)))
        self.enterContext(patch.multiple(checks, AGENTS=PROJECT / "AGENTS.md", **paths))
        self.enterContext(patch.multiple(installer, **paths))

        staged = checks.PROFILES["preflight"][0].read_bytes().replace(
            b"# The EC2 base config defines astra-research from astra.permissions.toml.",
            b"# Draft for EC2 preflight only. No test has established effective permissions.")
        tables = b"".join(checks.SHARED.read_bytes().splitlines(keepends=True)[2:])
        self.original = staged + b"\n" + TRUST + b"\n" + tables + b"\n" + TUI
        self.profile.write_bytes(self.original)

    def test_preflight_hook_agrees_with_profile(self):
        root = self.base.parent.parent
        (root / "work/context-events").mkdir(parents=True)
        for name in ("AGENTS.md", *check_context.hook.DOCUMENTS):
            (root / name).write_bytes((PROJECT / name).read_bytes())
        content = check_context.check(root.resolve(), "startup", "preflight")
        policy = checks.read_toml(checks.PROFILES["preflight"][0])["developer_instructions"]
        self.assertIn(policy.removeprefix("Preflight only. "), content)

    def test_only_slack_send_is_preapproved(self):
        installer.install()
        base = self.base.read_bytes()
        block = (b'[apps.asdk_app_69a1d78e929881919bba0dbda1f6436d.tools."slack.slack_send_message"]\n'
                 b'approval_mode = "approve"\n')
        self.assertIn(block, self.profile.read_bytes())
        self.profile.write_bytes(self.profile.read_bytes().replace(block, b""))
        installer.install()
        updated = self.profile.read_bytes()
        self.assertEqual(updated.count(block), 1)
        self.assertIn(TRUST, updated)
        self.assertIn(TUI, updated)
        self.assertEqual(self.base.read_bytes(), base)
        self.assertNotIn(b"[apps.", base)
        installer.install()
        self.assertEqual(self.profile.read_bytes(), updated)
        self.assertEqual(len(list(self.backups.iterdir())), 2)

    def test_resolver_upgrade_preserves_profile(self):
        installer.install()
        expected = self.base.read_bytes()
        profile = self.profile.read_bytes()
        rule = b'"/run/systemd/resolve" = "read"\n'
        self.assertEqual(expected.count(rule), 1)
        old = expected.replace(rule, b"")
        self.base.write_bytes(old)
        installer.install()
        self.assertEqual(self.base.read_bytes(), expected)
        self.assertEqual(self.profile.read_bytes(), profile)
        installer.install()
        self.assertEqual(len(list(self.backups.iterdir())), 2)
        self.assertEqual(self.base.read_bytes(), expected)

    def test_host_resolver_target(self):
        root = self.base.parent.parent
        directory = root / "run/systemd/resolve"
        directory.mkdir(parents=True)
        link = root / "etc/resolv.conf"
        link.parent.mkdir()
        link.symlink_to("../run/systemd/resolve/stub-resolv.conf")
        with self.assertRaises(FileNotFoundError):
            installer.check_host_resolver(link, directory)
        (directory / "stub-resolv.conf").write_text("nameserver 127.0.0.53\n")
        installer.check_host_resolver(link, directory)

    def test_upgrade_installed_ec2_settings(self):
        installer.install()
        current_base = self.base.read_bytes()
        current_profile = self.profile.read_bytes()
        old_base = current_base.replace(
            b'"/home/ubuntu/.codex/auth.json" = "deny"\n',
            b'"/home/ubuntu/.codex/auth.json" = "deny"\n'
            b'"/home/ubuntu/.claude/.credentials.json" = "deny"\n')
        previous = b"Preflight only. Run only the requested test. No research launch, scientific computations or external communication."
        old_profile = current_profile.replace(
            checks.read_toml(self.profile)["developer_instructions"].encode(), previous)
        self.assertNotEqual(current_base, old_base)
        self.assertNotEqual(current_profile, old_profile)
        self.base.write_bytes(old_base)
        self.profile.write_bytes(old_profile)
        installer.install()
        self.assertEqual(self.base.read_bytes(), current_base)
        self.assertEqual(self.profile.read_bytes(), current_profile)
        self.assertIn(b"explicitly authorizes both the test and its destination", current_profile)
        self.assertNotIn(b".credentials.json", current_base)
        installer.install()
        self.assertEqual(len(list(self.backups.iterdir())), 2)

    def test_migration_and_rerun(self):
        base = self.base.read_bytes()
        installer.install()
        snapshot, = self.backups.iterdir()
        self.assertEqual((snapshot / self.profile.name).read_bytes(), self.original)
        self.assertEqual((snapshot / self.base.name).read_bytes(), base)
        installed = self.profile.read_bytes()
        self.assertIn(TRUST, installed)
        self.assertIn(TUI, installed)
        self.assertNotIn("permissions", checks.read_toml(self.profile))
        self.assertIn(base, self.base.read_bytes())
        self.assertFalse(checks.PROFILES["research"][1].exists())
        installer.install()
        self.assertEqual(self.profile.read_bytes(), installed)
        self.assertEqual(list(self.backups.iterdir()), [snapshot])

    def test_report_changes_before_writing(self):
        base = self.base.read_bytes()
        altered = self.original.replace(b"timeout = 30", b"timeout = 90").replace(
            b'"/data" = "read"', b'"/data" = "write"')
        self.profile.write_bytes(altered)
        with self.assertRaises(ValueError) as result:
            installer.install()
        print("Expected rejection:", result.exception)
        self.assertIn("hooks.SessionStart[0].hooks[0].timeout: expected 30, found 90", str(result.exception))
        self.assertIn("filesystem./data: expected 'read', found 'write'", str(result.exception))
        self.assertEqual(self.base.read_bytes(), base)
        self.assertEqual(self.profile.read_bytes(), altered)
        self.assertFalse(self.backups.exists())

    def test_installed_profile_drift(self):
        installer.install()
        self.profile.write_bytes(self.profile.read_bytes().replace(b"approval_policy = \"never\"",
                                                                   b"approval_policy = \"on-request\""))
        with self.assertRaisesRegex(ValueError, "approval_policy: expected 'never', found 'on-request'"):
            checks.check_installed("preflight")


if __name__ == "__main__":
    print("Local fixture directory", RUN)
    unittest.main(verbosity=2)
