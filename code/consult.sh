#!/usr/bin/env bash
# research/code/consult.sh
set -euo pipefail
source "$(dirname "$0")/activate.sh"
folder="$RESEARCH/reviews/$1"
test -s "$folder/prompt.txt"
test ! -e "$folder/answer.json"
cd "$WORK/scratch"
bash "$ASTRA_ROOT/setup/claude.bash" --safe-mode --print --model claude-opus-5-5 \
  --tools "" --strict-mcp-config --disallowedTools "mcp__*" \
  --no-session-persistence --output-format json "$(cat "$folder/prompt.txt")" > "$folder/answer.json"
"$PY" - "$folder" <<'PY'
import json,sys
from pathlib import Path
p=Path(sys.argv[1])
out=json.loads((p/'answer.json').read_text())
usage={key:item.get('outputTokens',0) for key,item in out.get('modelUsage',{}).items()}
print('status',out.get('subtype'),out.get('is_error'),'output tokens by model',usage)
assert out.get('subtype')=='success' and not out.get('is_error')
assert out['result'] and any(tokens>0 for tokens in usage.values())
if not usage.get("claude-opus-5-5"):
    print("Requested Opus 5.5 supplied no output. Attribute response to the model reporting positive output.")
(p/'response.md').write_text("<!-- reviews/"+p.name+"/response.md -->\n\n"+out['result']+"\n")
PY
