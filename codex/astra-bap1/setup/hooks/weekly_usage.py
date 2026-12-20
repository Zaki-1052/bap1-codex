# setup/hooks/weekly_usage.py
"""Read the seven-day Codex account window and advise Astra after tool calls."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
from uuid import UUID

ROOT = Path("/data2/codex")
HOME = "/home/ubuntu/astra-codex"
LOGS = ROOT / "work/context-events/weekly"
INTERVAL = 300
WEEK_MINUTES = 7 * 24 * 60


def weekly_remaining(result, now):
    """Match the Codex bucket and duration, independent of primary/secondary order."""
    buckets = result.get("rateLimitsByLimitId")
    limits = buckets.get("codex") if buckets else result["rateLimits"]
    if not limits or limits.get("limitId") not in (None, "codex"):
        raise ValueError("No unambiguous Codex account bucket")
    windows = [limits.get(name) for name in ("primary", "secondary")]
    weekly = [w for w in windows if w and w.get("windowDurationMins") == WEEK_MINUTES]
    if len(weekly) != 1:
        raise ValueError("Expected one weekly window, got durations in minutes: " +
                         repr([w.get("windowDurationMins") for w in windows if w]))
    used = weekly[0]["usedPercent"]
    reset = weekly[0].get("resetsAt")
    if type(used) not in (int, float) or not 0 <= used <= 100:
        raise ValueError(f"Invalid weekly usedPercent: {used!r}")
    if reset is not None and (type(reset) not in (int, float) or reset <= now):
        raise ValueError(f"Invalid or expired weekly resetsAt: {reset!r}")
    return {"remaining": 100 - used, "resetsAt": reset}


def request(server, message):
    server.stdin.write((json.dumps(message) + "\n").encode())
    server.stdin.flush()
    if "id" not in message:
        return
    for line in server.stdout:
        response = json.loads(line)
        if response.get("id") != message["id"]:
            continue
        if "error" in response:
            raise RuntimeError(f"{message['method']}: {response['error']}")
        return response["result"]
    raise RuntimeError(f"Codex closed stdout during {message['method']}")


def timeout(signum, frame):
    raise TimeoutError("Codex rate-limit read exceeded 15 seconds")


def read_account():
    # This short-lived stdio client never opens a thread or starts a model turn.
    server = subprocess.Popen(["codex", "app-server"], cwd=str(ROOT),
                              env=dict(os.environ, CODEX_HOME=HOME),
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    signal.signal(signal.SIGALRM, timeout)
    signal.alarm(15)
    try:
        request(server, {"method": "initialize", "id": 1, "params": {
            "clientInfo": {"name": "astra_usage", "title": "Astra usage", "version": "1.0"}}})
        request(server, {"method": "initialized", "params": {}})
        result = request(server, {"method": "account/rateLimits/read", "id": 2})
        return weekly_remaining(result, time.time())
    finally:
        signal.alarm(0)
        server.stdin.close()
        try:
            server.wait(timeout=2)
        except subprocess.TimeoutExpired:
            # Only the private stdio helper belongs to this hook.
            server.terminate()
            server.wait(timeout=2)
        server.stdout.close()


def notice(sample):
    if "error" in sample:
        return ("unknown", "Weekly Codex reserve check failed: " + sample["error"] +
                ". Remaining usage is unknown. Primary Astra: tell Zara once, save progress "
                "and ask for the weekly reading. Do not estimate it from context. "
                "Delegates: report this to primary Astra only.")
    left = sample["remaining"]
    status = f"Codex weekly account limit: {left:g}% remaining."
    if left > 40:
        return "active", status + " Start wrapping up at 40% remaining. You may finish earlier."
    if left <= 30:
        stage = "reserve"
        action = ("Wrap up now. Record it in STATUS.md and CONTINUATION.md. The reserve is "
                  "at risk. Save the synthesis, checkpoint remaining work and account for "
                  "all jobs. Notify Zara and ask before spending further.")
    else:
        stage = "wrap"
        action = ("Begin wrap-up now. Record it in STATUS.md and CONTINUATION.md, tell Zara "
                  "once, finish active work, collect delegates, complete the synthesis backlog, "
                  "verify and deliver. Aim to finish with 30–40% remaining.")
    return stage, (status + " Primary Astra: " + action + " Open no new investigations. "
                   "Do not kill jobs. Delegates: finish your assignment and report promptly "
                   "to primary Astra. Only primary Astra contacts Zara.")


def after_tool(event):
    if event["hook_event_name"] != "PostToolUse":
        raise ValueError("Expected PostToolUse")
    session = str(UUID(event["session_id"]))
    turn = event["turn_id"]
    LOGS.mkdir(exist_ok=True)
    if LOGS.resolve() != LOGS:
        raise ValueError(f"Unexpected symlink in {LOGS}")
    path = LOGS / (session + ".jsonl")
    fd = os.open(str(path), os.O_RDWR | os.O_CREAT | os.O_APPEND | os.O_NOFOLLOW, 0o600)
    with os.fdopen(fd, "a+", encoding="utf-8") as log:
        try:
            fcntl.flock(log, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return
        log.seek(0)
        last = None
        for line in log:
            last = json.loads(line)
        now = time.time()
        fresh = (last and 0 <= now - last["time"] < INTERVAL and
                 (last.get("resetsAt") is None or last["resetsAt"] > now))
        if fresh:
            if last["stage"] == "active" or turn in last["notified"]:
                return
            sample = last
        else:
            try:
                sample = read_account()
            except (OSError, RuntimeError, ValueError, KeyError, TypeError,
                    subprocess.SubprocessError) as exc:
                sample = {"error": f"{type(exc).__name__}: {exc}"}
            sample["time"] = now
            sample["notified"] = []
            if last and now - last["time"] < 2 * INTERVAL:
                if notice(sample)[0] == last["stage"]:
                    sample["notified"] = last["notified"]
        stage, message = notice(sample)
        send = (turn not in sample["notified"] and
                (stage != "active" or not last or last["stage"] == "unknown"))
        sample["stage"] = stage
        if send:
            sample["notified"].append(turn)
        log.write(json.dumps(sample) + "\n")
    if send:
        print(json.dumps({"hookSpecificOutput": {"hookEventName": "PostToolUse",
                                                  "additionalContext": message}}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Read the account once without hook state")
    if parser.parse_args().check:
        reading = read_account()
        print(json.dumps(reading), notice(reading)[1])
    else:
        after_tool(json.load(sys.stdin))
