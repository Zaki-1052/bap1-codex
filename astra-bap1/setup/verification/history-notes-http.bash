# setup/verification/history-notes-http.bash
(
set -o pipefail
python3 -c '
import re, sqlite3
from contextlib import closing

uri = "file:/home/ubuntu/.codex/logs_2.sqlite?mode=ro"
sql = """
SELECT datetime(ts, ?), thread_id, feedback_log_body
FROM logs
WHERE ts BETWEEN ? AND ?
  AND (feedback_log_body LIKE ? OR feedback_log_body LIKE ?)
ORDER BY ts, ts_nanos, id
"""
params = ("unixepoch", 1797509117 - 120, 1797509448 + 120,
          "%/alpha/history/v2/%", "%/alpha/notes/v2/%")
with closing(sqlite3.connect(uri, uri=True)) as db:
    rows = db.execute(sql, params).fetchall()

print("Rows mentioning endpoints:", len(rows))
for utc, thread, body in rows:
    event = re.search(r"Request (completed|failed)\b.*?\burl=\S*?(/alpha/(?:history|notes)/v2/\w+)", body)
    if event:
        status = re.search(r"\bstatus=(\d{3})\b", body[event.end():])
        print(utc, "UTC", thread, event[2], event[1], status[1] if status else "no HTTP status")
' 2>&1 | tee -a /data2/codex/history-notes-http.txt
)
