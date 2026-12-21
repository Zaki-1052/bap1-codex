# setup/verification/check_context.py
"""Exercise the loader against real documents and separate persistent fixtures."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import sys
import uuid

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "hooks"))
import load_research_context as hook


def expect(test, label):
    if not test:
        raise AssertionError(label)
    print("PASS", label, flush=True)


def check(root, source, mode, reason=None):
    event = dict(hook_event_name="SessionStart", source=source,
                 session_id=str(uuid.uuid4()), cwd=str(root))
    response = hook.respond(root, mode, io.StringIO(json.dumps(event)))
    entries = [json.loads(f.read_text()) for f in (root / "work/context-events").glob("*.json")]
    entry, = [e for e in entries if e["session_id"] == event["session_id"]]
    label = f"{mode} {source}"
    if reason is not None:
        expect(response["continue"] is False and reason in response["stopReason"]
               and entry["result"] == "stop" and "hookSpecificOutput" not in response,
               f"{label} stops on {reason}")
        return
    output = response["hookSpecificOutput"]
    content = output["additionalContext"]
    expect(output["hookEventName"] == "SessionStart" and entry["result"] == "prepared"
           and entry["context_bytes"] == len(content.encode()), label)
    for name, info in entry["files"].items():
        data = (root / name).read_bytes()
        if name != "AGENTS.md" and data.decode() not in content:
            raise AssertionError(f"Incomplete {name}")
        if info != {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}:
            raise AssertionError(f"Incorrect audit for {name}")
    phase = f"BEGIN reference {hook.PHASE_DOCUMENT}\n"
    expect((phase in content) == (mode == "research") and
           (hook.PHASE_DOCUMENT in entry["files"]) == (mode == "research"),
           f"{label} phase reference scope")
    if mode == "preflight":
        if not (content.startswith("START ") and
                "services, Claude Code and subagents" in content and
                "Zara explicitly authorizes both the test and its destination" in content and
                "Never launch research, send messages" not in content):
            raise AssertionError("Unexpected preflight integration permissions")
        for mark in entry["markers"]:
            if mark not in content:
                raise AssertionError("Missing test marker")
    return content


def exercise(base):
    root = base / "work/preflight/context-tests" / uuid.uuid4().hex
    print("Fixtures", root, flush=True)
    (root / "work/context-events").mkdir(parents=True)
    for name in ("AGENTS.md", *hook.DOCUMENTS):
        (root / name).write_bytes((base / name).read_bytes())
    check(root, "startup", "research", hook.PHASE_DOCUMENT)
    (root / hook.PHASE_DOCUMENT).write_bytes((base / hook.PHASE_DOCUMENT).read_bytes())
    for mode, path in [("preflight", "work/preflight/continuity"), ("research", "research")]:
        directory = root / path
        (directory / "memory").mkdir(parents=True)
        check(root, "startup", mode)
        check(root, "compact", mode, "Missing recovery records")
        (directory / "STATUS.md").write_text("Pending verification")
        check(root, "resume", mode, "Missing recovery records")
        for name in ("CONTINUATION.md", "memory/MEMORY.md"):
            (directory / name).write_text(f"Exercise only {mode} {name}")
        for source in sorted(hook.SOURCES):
            result = check(root, source, mode)
            for name in hook.RECORDS:
                expect((directory / name).read_text() in result, f"{source} {mode} {name}")
        with (directory / "CONTINUATION.md").open("a") as out:
            out.write("\nRevised exercise")
        expect("Revised exercise" in check(root, "compact", mode), "Updated records")
    missing = base / "work/preflight/context-tests" / uuid.uuid4().hex
    (missing / "work/context-events").mkdir(parents=True)
    (missing / "AGENTS.md").write_bytes((root / "AGENTS.md").read_bytes())
    check(missing, "startup", "preflight", "GOAL.md")
    (missing / "GOAL.md").symlink_to(root / "GOAL.md")
    check(missing, "startup", "preflight", "symlink")
    with (root / "CONTEXT.md").open("a") as out:
        out.write("x" * hook.MAX_BYTES)
    check(root, "compact", "preflight", "exceeds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    exercise(parser.parse_args().root.resolve(strict=True))
