# research/reviews/opus_audit/norm_literature/code/grep_claims.py
# Print sentences from a plain-text full text that match a regex, so each
# claim in review.md can be tied to a verbatim sentence. Usage:
#   grep_claims.py file.txt 'regex' [max_hits]
import re, sys
txt = open(sys.argv[1]).read()
pat = re.compile(sys.argv[2], re.I)
mx = int(sys.argv[3]) if len(sys.argv) > 3 else 6
sents = re.split(r"(?<=[.!?])\s+(?=[A-Z(])", txt)
n = 0
for s in sents:
    if pat.search(s):
        print("  >", s.strip()[:600]); n += 1
        if n >= mx: break
if n == 0: print("  (no match)")
