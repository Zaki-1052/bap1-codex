"""setup/verification/production_home.py

Install or compare the EC2 research config in Astra's own Codex home.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tomllib
from uuid import uuid4

import tomli_w

from check_setup import (
    BASE, PREFLIGHT, PROFILE, PROFILES, ROOT, check_base, check_profile, check_shared,
    compare_settings, read_toml, require,
)

ASTRA_HOME = Path("/home/ubuntu/astra-codex")
CONFIG = ASTRA_HOME / "config.toml"
LAB_ENVS = "/home/ubuntu/miniconda3/envs"


def check_shell_settings(preflight, research):
    """Production searches the private Conda directory first, then the lab directory."""
    key = "shell_environment_policy"
    policy = read_toml(PROFILES["preflight"][0])[key]
    compare_settings(PREFLIGHT, {key: policy}, {key: preflight.get(key)})
    private = policy["set"]["CONDA_ENVS_PATH"]
    expected = policy | {"set": policy["set"] | {"CONDA_ENVS_PATH": f"{private}:{LAB_ENVS}"}}
    compare_settings(PROFILES["research"][0], {key: expected}, {key: research.get(key)})


def research_settings():
    base = read_toml(BASE)
    shared = check_shared()
    check_base(base, shared)
    research = check_profile(PROFILES["research"][0], "research")
    preflight = read_toml(PREFLIGHT)
    require(preflight.get("apps") == research["apps"], "Slack settings differ from preflight")
    check_shell_settings(preflight, research)

    # Carry over the EC2 client settings. Trust and project history stay in their own home.
    config = {key: base[key] for key in (
        "marketplaces", "plugins", "mcp_servers", "tui", "model_reasoning_effort",
    ) if key in base}
    if "tui" in preflight:
        config["tui"] = config.get("tui", {}) | preflight["tui"]
    config.update(research)
    config["cli_auth_credentials_store"] = "file"
    config["sqlite_home"] = str(ASTRA_HOME)
    config["permissions"] = shared["permissions"]
    filesystem = config["permissions"][PROFILE]["filesystem"]
    filesystem[str(ASTRA_HOME / "auth.json")] = "deny"
    filesystem[str(ROOT / "research" / ".git")] = "write"
    return config


def changed_keys(expected, actual, prefix=""):
    for name in sorted(expected.keys() | actual.keys()):
        key = prefix + name
        if name not in expected or name not in actual:
            yield key
        elif isinstance(expected[name], dict) and isinstance(actual[name], dict):
            yield from changed_keys(expected[name], actual[name], key + ".")
        elif type(expected[name]) is not type(actual[name]) or expected[name] != actual[name]:
            yield key


def verify(expected):
    installed = read_toml(CONFIG)
    key = "shell_environment_policy"
    compare_settings(CONFIG, {key: expected[key]}, {key: installed.get(key)})
    # Codex stores interactive preferences, hook trust and workspace choices at runtime.
    installed.get("hooks", {}).pop("state", None)
    for key in ("projects", "notice", "tui"):
        installed.pop(key, None)
    compared = {key: value for key, value in expected.items() if key != "tui"}
    differences = list(changed_keys(compared, installed))
    require(not differences, f"{CONFIG} differs at: {', '.join(differences)}")
    print("Verified", CONFIG, "model", installed["model"], "permissions", PROFILE,
          "approval", installed["approval_policy"])
    print("SessionStart", installed["hooks"]["SessionStart"][0]["hooks"][0]["command"])
    for name in ("marketplaces", "plugins", "mcp_servers"):
        print(name, sorted(installed.get(name, {})))


def install_phase_two():
    """Check live references and usage, then add only the new PostToolUse section."""
    sys.path.insert(0, str(ROOT / "setup/hooks"))
    import load_research_context as loader

    staged = PROFILES["research"][0]
    candidate = check_profile(staged, "research")
    original = CONFIG.read_bytes()
    installed = tomllib.loads(original.decode())
    require(installed["default_permissions"] == PROFILE, "Unexpected production profile")
    compare_settings(CONFIG, candidate["hooks"]["SessionStart"], installed["hooks"]["SessionStart"])
    expected = candidate["hooks"]["PostToolUse"]
    if "PostToolUse" in installed["hooks"]:
        compare_settings(CONFIG, expected, installed["hooks"]["PostToolUse"])

    audit = {"files": {}}
    event = dict(hook_event_name="SessionStart", source="startup",
                 session_id=str(uuid4()), cwd=str(ROOT))
    loader.assemble(ROOT, "research", event, audit)
    require(audit["records"] == "complete", "Phase 2 needs all three existing recovery files")
    print("Phase 2 context bytes", audit["context_bytes"], "of", loader.MAX_BYTES,
          "with", *audit["files"], flush=True)
    subprocess.run(["/usr/bin/python3", "-I", "-B", str(ROOT / "setup/hooks/weekly_usage.py"),
                    "--check"], check=True)

    if "PostToolUse" in installed["hooks"]:
        print("Weekly reminder already installed", CONFIG)
        return
    addition = tomli_w.dumps({"hooks": {"PostToolUse": expected}}).encode()
    updated = original + b"\n" + addition
    installed["hooks"]["PostToolUse"] = expected
    compare_settings(CONFIG, installed, tomllib.loads(updated.decode()))
    backup = ASTRA_HOME.parent / "astra-config-backups" / uuid4().hex
    backup.mkdir(parents=True, mode=0o700)
    shutil.copy2(CONFIG, backup / CONFIG.name)
    print("Backup", backup / CONFIG.name, flush=True)
    pending = backup / "phase-two.toml"
    pending.write_bytes(updated)
    require(CONFIG.read_bytes() == original, "Config changed during checks. No update installed.")
    pending.replace(CONFIG)
    compare_settings(CONFIG, installed, read_toml(CONFIG))
    print("Added PostToolUse", CONFIG, "Review the new hook in /hooks.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("install", "verify", "phase-two"))
    args = parser.parse_args()
    require(os.environ.get("CODEX_HOME") == str(ASTRA_HOME), f"Set CODEX_HOME={ASTRA_HOME}")
    require(ASTRA_HOME.resolve() == ASTRA_HOME and not CONFIG.is_symlink(),
            f"Expected an independent directory and regular config at {CONFIG}")
    if args.action == "phase-two":
        install_phase_two()
        return
    expected = research_settings()
    if args.action == "install" and not CONFIG.exists():
        encoded = tomli_w.dumps(expected)
        require(tomllib.loads(encoded) == expected, "Production TOML round trip failed")
        ASTRA_HOME.mkdir(mode=0o700, exist_ok=True)
        with CONFIG.open("x", encoding="utf-8") as stream:
            stream.write(encoded)
        print("Installed", CONFIG)
    verify(expected)


if __name__ == "__main__":
    os.umask(0o077)
    main()
