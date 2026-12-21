# setup/verification/fork-diagnostics.bash
(
  work=/data2/codex/work
  events=$work/context-events
  printf '\nCodex log since the Step 16 resume (UTC)\n'
  /usr/bin/python3 -I -B -c '
import sqlite3
from contextlib import closing

uri = "file:/home/ubuntu/.codex/logs_2.sqlite?mode=ro"
start = "2026-12-18 00:39:17"
terms = ("fork", "permission", "rules", "denied", "failed", "error")
with closing(sqlite3.connect(uri, uri=True)) as db:
    rows = db.execute("""
        SELECT datetime(ts, ?), id, thread_id, feedback_log_body
        FROM logs WHERE ts >= CAST(strftime(?, ?) AS INTEGER)
        ORDER BY ts, ts_nanos, id
    """, ("unixepoch", "%s", start))
    total = hits = 0
    for utc, row, thread, body in rows:
        total += 1
        if body and any(term in body.lower() for term in terms):
            hits += 1
            print(utc, row, thread, body)
    print("Rows scanned:", total, "Matches:", hits)
'
  printf 'SQLite exit: %s\nHook events newer than Step 16\n' "$?"
  find "$events" -name '*.json' -newer "$events/e05d024cf8981ddd8e5998ccfa4ad2c1.json" -print -exec cat {} +
  printf 'Find exit: %s\nRecovery files\n' "$?"
  sha256sum "$work"/preflight/continuity/{STATUS.md,CONTINUATION.md,memory/MEMORY.md}
  printf 'sha256sum exit: %s\n' "$?"
) 2>&1 | tee -a /data2/codex/work/preflight/fork-diagnostics.txt
printf 'Diagnostic shell exit: %s   tee exit: %s\n' "${PIPESTATUS[@]}"
