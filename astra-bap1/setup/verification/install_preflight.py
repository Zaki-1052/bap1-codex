# setup/verification/install_preflight.py
"""Install the shared EC2 rules and the preflight profile only."""
import os
from difflib import unified_diff
from pathlib import Path
import shutil
import tomllib
from uuid import uuid4

from check_setup import (
    BASE, HOME, PREFLIGHT, PROFILE, PROFILES, RESOLVER_DIR, SHARED, SLACK_APP, SLACK_SEND,
    check_base, check_installed, check_profiles, compare_settings, expected_profile, require,
)

OLD_INSTRUCTIONS = (
    "Preflight only. Run only the requested test. "
    "No research launch, scientific computations or external communication."
)
CLAUDE_PATH = "/home/ubuntu/.claude/.credentials.json"


def check_host_resolver(resolv_conf, directory):
    target = resolv_conf.resolve(strict=True)
    require(target.parent == directory.resolve(strict=True),
            f"Host resolver {target} is outside {directory}")
    entries = [line.split() for line in target.read_text().splitlines()]
    servers = [entry[1] for entry in entries if len(entry) >= 2 and entry[0] == "nameserver"]
    require(servers, f"No nameserver in {target}")
    print("Host resolver", target, "nameservers", *servers, flush=True)


def add_resolver_read(original, config):
    rules = config.get("permissions", {}).get(PROFILE)
    if rules is None or str(RESOLVER_DIR) in rules.get("filesystem", {}):
        return original
    header = f"[permissions.{PROFILE}.filesystem]\n".encode()
    require(original.count(header) == 1, f"Expected one {header.decode().strip()} table")
    rule = f'"{RESOLVER_DIR}" = "read"\n'.encode()
    return original.replace(header, header + rule, 1)


def migrate_claude_rule(original, config):
    policy = config.get("permissions", {}).get(PROFILE, {}).get("filesystem", {})
    if policy.get(CLAUDE_PATH) != "deny":
        return original
    line = f'"{CLAUDE_PATH}" = "deny"'.encode()
    lines = original.splitlines(keepends=True)
    matches = [index for index, item in enumerate(lines) if item.strip() == line]
    require(len(matches) == 1, f"Expected one standalone rule for {CLAUDE_PATH}")
    lines.pop(matches[0])
    return b"".join(lines)


def prepare_base(original, shared):
    base = tomllib.loads(original.decode("utf-8"))
    candidate = migrate_claude_rule(original, base)
    candidate = add_resolver_read(candidate, base)
    if "default_permissions" not in base:
        candidate = b'default_permissions = ":workspace"\n' + candidate
    if PROFILE not in base.get("permissions", {}):
        candidate += b"\n\n" + SHARED.read_bytes()
    parsed = tomllib.loads(candidate.decode("utf-8"))
    check_base(parsed, shared)
    expected = base | {
        "default_permissions": ":workspace",
        "permissions": base.get("permissions", {}) | shared["permissions"],
    }
    compare_settings(BASE, expected, parsed)
    return candidate


def prepare_preflight(original, staged, shared):
    installed = tomllib.loads(original.decode("utf-8"))
    expected = expected_profile(staged, installed)
    original = migrate_claude_rule(original, installed)
    original = add_resolver_read(original, installed)
    if "apps" not in installed:
        original += (f'\n[apps.{SLACK_APP}.tools."{SLACK_SEND}"]\n'
                     'approval_mode = "approve"\n').encode()
    if installed.get("developer_instructions") == OLD_INSTRUCTIONS:
        previous = f'developer_instructions = "{OLD_INSTRUCTIONS}"'.encode()
        replacement, = (line for line in staged.read_bytes().splitlines()
                        if line.startswith(b"developer_instructions = "))
        require(original.count(previous) == 1, "Unexpected preflight instruction layout")
        original = original.replace(previous, replacement, 1)
    installed = tomllib.loads(original.decode("utf-8"))
    if "permissions" not in installed:
        compare_settings(PREFLIGHT, expected, installed)
        return original

    compare_settings(PREFLIGHT, expected | shared, installed)
    # Keep the original bytes outside the two adjacent EC2 permission tables.
    source = SHARED.read_bytes()
    block = source[source.index(f"[permissions.{PROFILE}.filesystem]".encode()):].rstrip()
    if original.count(block) != 1:
        diff = unified_diff(
            (staged.read_text() + "\n" + source.decode()).splitlines(),
            original.decode().splitlines(), "staged + shared", str(PREFLIGHT), lineterm="",
        )
        raise ValueError("Expected one contiguous permission block. File layout differs.\n"
                         + "\n".join(diff))
    candidate = original.replace(block, b"", 1)
    compare_settings(PREFLIGHT, expected, tomllib.loads(candidate.decode("utf-8")))
    return candidate


def install():
    require(Path(os.environ.get("CODEX_HOME", Path.home() / ".codex")).resolve() == HOME,
            f"Run as ubuntu with Codex home {HOME}")
    require(not BASE.is_symlink() and not PREFLIGHT.is_symlink(), "Review linked Codex config files")
    shared = check_profiles()
    staged, _ = PROFILES["preflight"]
    original = BASE.read_bytes()
    candidate = prepare_base(original, shared)
    updates = {}
    if candidate != original:
        updates[BASE] = candidate
    if PREFLIGHT.exists():
        installed = PREFLIGHT.read_bytes()
        migrated = prepare_preflight(installed, staged, shared)
        if installed != migrated:
            updates[PREFLIGHT] = migrated
    else:
        updates[PREFLIGHT] = staged.read_bytes()

    if updates:
        backup = HOME.parent / "astra-config-backups" / uuid4().hex
        backup.mkdir(parents=True, mode=0o700)
        print("Backup directory", backup, flush=True)
        for path in (BASE, PREFLIGHT):
            if path.exists():
                shutil.copy2(path, backup / path.name)
        for path, data in updates.items():
            pending = backup / ("new-" + path.name)
            pending.write_bytes(data)
            pending.replace(path)
            print("Installed", path, flush=True)
    check_installed("preflight")


if __name__ == "__main__":
    os.umask(0o077)
    check_host_resolver(Path("/etc/resolv.conf"), RESOLVER_DIR)
    install()
