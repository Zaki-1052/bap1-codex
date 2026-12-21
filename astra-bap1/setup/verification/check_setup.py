# setup/verification/check_setup.py
"""Check staged and installed EC2 settings and compare hook audits with disk."""
import argparse
import hashlib
import json
from pathlib import Path
import tomllib

ROOT = Path("/data2/codex")
AGENTS = ROOT / "AGENTS.md"
STAGED = ROOT / "setup/configuration"
HOME = Path("/home/ubuntu/.codex")
BASE = HOME / "config.toml"
SHARED = STAGED / "astra.permissions.toml"
PREFLIGHT = HOME / "astra-preflight.config.toml"
PROFILE = "astra-research"
RESOLVER_DIR = Path("/run/systemd/resolve")
SLACK_APP = "asdk_app_69a1d78e929881919bba0dbda1f6436d"
SLACK_SEND = "slack.slack_send_message"
PROFILES = {
    "preflight": (STAGED / "astra.preflight.toml", PREFLIGHT),
    "research": (STAGED / "astra.candidate.toml", HOME / "astra.config.toml"),
}


def require(value, message):
    if not value:
        raise ValueError(message)


def read_toml(file):
    with file.open("rb") as stream:
        return tomllib.load(stream)


def setting_differences(expected, actual, path=""):
    """Yield only changed values, including changes inside hook arrays."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        for key in sorted(expected.keys() | actual.keys()):
            name = f"{path}.{key}" if path else key
            if key not in actual:
                yield f"{name}: expected {expected[key]!r}, found <missing>"
            elif key not in expected:
                yield f"{name}: expected <absent>, found {actual[key]!r}"
            else:
                yield from setting_differences(expected[key], actual[key], name)
    elif isinstance(expected, list) and isinstance(actual, list) and len(expected) == len(actual):
        for index, (left, right) in enumerate(zip(expected, actual)):
            yield from setting_differences(left, right, f"{path}[{index}]")
    elif type(expected) is not type(actual) or expected != actual:
        yield f"{path}: expected {expected!r}, found {actual!r}"


def compare_settings(file, expected, actual):
    differences = list(setting_differences(expected, actual))
    if differences:
        raise ValueError(f"Settings differ in {file}\n" + "\n".join(differences))


def expected_profile(staged, installed):
    """Codex saves hook trust and terminal preferences in the selected profile."""
    expected = read_toml(staged)
    if "tui" in installed and "tui" not in expected:
        expected["tui"] = installed["tui"]
    hooks = installed.get("hooks", {})
    if isinstance(hooks, dict) and "state" in hooks and "state" not in expected["hooks"]:
        expected["hooks"]["state"] = hooks["state"]
    return expected


def check_shared():
    shared = read_toml(SHARED)
    require(set(shared) == {"permissions"} and set(shared["permissions"]) == {PROFILE},
            f"{SHARED} must contain only the shared {PROFILE} definition")
    rules = shared["permissions"][PROFILE]
    require(rules["network"] == {"enabled": True}, "Unexpected Astra network settings")
    policy = rules["filesystem"]
    writes = {key for key, value in policy.items() if value == "write"}
    require(writes == {str(ROOT / d) for d in ("work", "repos", "research")}, str(writes))
    for path in (":minimal", str(RESOLVER_DIR), str(ROOT), str(ROOT / "sources"), "/data",
                 "/data2/rs_256", "/media/rs_256", "/home/ubuntu"):
        require(policy[path] == "read", f"Expected read access to {path}")
    for name in (".ssh", ".aws", ".gnupg", ".codex/auth.json"):
        require(policy[f"/home/ubuntu/{name}"] == "deny", f"Expected deny for {name}")
    for path in ("/home/ubuntu/.claude", "/home/ubuntu/.claude/.credentials.json"):
        require(path not in policy, f"{path} must inherit read-only home access")
    return shared


def check_profile(file, mode):
    config = read_toml(file)
    unexpected = set(config) & {"permissions", "network", "sandbox_mode", "sandbox_workspace_write"}
    require(not unexpected, f"{file} contains local permission settings: {sorted(unexpected)}")
    require(config["default_permissions"] == PROFILE, f"Wrong permission selector in {file}")
    features = config["features"]
    require(features["hooks"] and features["token_budget"]["enabled"], "Missing hooks or budget")
    require(not features["context_management"]["experimental_mode"], "Unexpected experimental mode")
    require(not features["token_budget"]["use_history_notes_extension"], "Unexpected HTTP extension")
    require(config["approval_policy"] == "never", "Unexpected approvals")
    expected_apps = {SLACK_APP: {"tools": {SLACK_SEND: {"approval_mode": "approve"}}}}
    compare_settings(file, {"apps": expected_apps}, {"apps": config.get("apps")})
    start, = config["hooks"]["SessionStart"]
    command, = start["hooks"]
    require(command["additionalContextLimit"] == 0 and command["type"] == "command", str(command))
    require(command["command"] == f"/usr/bin/python3 -I -B {ROOT}/setup/hooks/load_research_context.py --mode {mode}",
            "Unexpected hook command")
    if mode == "research":
        expected_usage = [{"matcher": ".*", "hooks": [{
            "type": "command", "timeout": 25,
            "command": f"/usr/bin/python3 -I -B {ROOT}/setup/hooks/weekly_usage.py",
        }]}]
        compare_settings(file, {"PostToolUse": expected_usage},
                         {"PostToolUse": config["hooks"].get("PostToolUse")})
    else:
        require("PostToolUse" not in config["hooks"], "Keep weekly checks out of preflight")
    require(AGENTS.stat().st_size <= config["project_doc_max_bytes"], "AGENTS too long")
    print("Checked", file, mode)
    return config


def check_profiles():
    shared = check_shared()
    for mode, (file, _) in PROFILES.items():
        check_profile(file, mode)
    return shared


def check_base(base, shared):
    actual = {key: base[key] for key in ("default_permissions", "sandbox_mode",
                                        "sandbox_workspace_write") if key in base}
    actual["permissions"] = {key: rules for key, rules in base.get("permissions", {}).items()
                             if key == PROFILE}
    compare_settings(BASE, {"default_permissions": ":workspace", **shared}, actual)


def check_installed(mode):
    base = read_toml(BASE)
    check_base(base, check_shared())
    staged, installed = PROFILES[mode]
    profile = read_toml(installed)
    compare_settings(installed, expected_profile(staged, profile), profile)
    check_profile(installed, mode)
    print(f"EC2 files checked. Base :workspace, {mode} {PROFILE} (never).")


def check_event(since=None, parent=None):
    events = sorted((ROOT / "work/context-events").glob("*.json"), key=lambda p: p.stat().st_mtime_ns)
    if since is not None:
        events = [p for p in events if p.stat().st_mtime >= since]
        for path in events:
            item = json.loads(path.read_text())
            print(path.name, item.get("source"), item.get("session_id"), item.get("result"), item.get("reason", ""))
        require(len(events) == 1, f"Expected one new fork audit, found {len(events)}")
    require(events, "No hook audit")
    event = json.loads(events[-1].read_text())
    if since is None:
        print(events[-1], json.dumps(event, indent=2))
    else:
        require(event["mode"] == "preflight" and event["source"] == "fork", "Expected preflight fork")
        require(event["session_id"] and event["session_id"] != parent, "Expected a new session")
        require(event["records"] == "complete", "Missing fork records")
        require(len(event["markers"]) == 3, "Missing fork markers")
    require(event["result"] == "prepared", "Hook did not prepare the context")
    required = {"AGENTS.md", "GOAL.md", "CONTEXT.md", "WORKSPACE.md"}
    if event["mode"] == "research":
        required.add("PHASE_2.md")
    if since is not None:
        required.update("work/preflight/continuity/" + name for name in
                        ("STATUS.md", "CONTINUATION.md", "memory/MEMORY.md"))
    require(required.issubset(event["files"]), "Missing root document")
    for name in required:
        data = (ROOT / name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == event["files"][name]["sha256"], name)
    print(f"{len(required)} file hashes match. Compare the TUI with the audit:")
    print(event["session_id"], event["source"], *event.get("markers", []))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    operations = parser.add_subparsers(dest="operation", required=True)
    operations.add_parser("profiles")
    operations.add_parser("event")
    installed = operations.add_parser("installed")
    installed.add_argument("mode", choices=PROFILES)
    fork = operations.add_parser("fork")
    fork.add_argument("--since", type=int, required=True)
    fork.add_argument("--parent", required=True)
    args = parser.parse_args()
    if args.operation == "profiles":
        check_profiles()
    elif args.operation == "installed":
        check_installed(args.mode)
    elif args.operation == "fork":
        check_event(args.since, args.parent)
    else:
        check_event()
