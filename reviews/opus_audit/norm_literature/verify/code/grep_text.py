# research/reviews/opus_audit/norm_literature/verify/code/grep_text.py
# Strip XML/HTML tags from a downloaded source and print every match of each
# regex (case-insensitive) with surrounding context. Whitespace is collapsed.
# Usage: python -I grep_text.py FILE CONTEXT_CHARS REGEX [REGEX ...]
import html
import re
import sys


def plain(path):
    raw = open(path, "rb").read().decode("utf-8", "replace")
    raw = re.sub(r"<script.*?</script>|<style.*?</style>", " ", raw, flags=re.S | re.I)
    txt = re.sub(r"<[^>]+>", " ", raw)
    txt = html.unescape(txt)
    return re.sub(r"\s+", " ", txt)


def main():
    path, ctx = sys.argv[1], int(sys.argv[2])
    txt = plain(path)
    print(f"## {path} ({len(txt)} chars of text)")
    for pat in sys.argv[3:]:
        hits = list(re.finditer(pat, txt, flags=re.I))
        print(f"### /{pat}/ : {len(hits)} match(es)")
        for m in hits[:6]:
            a, b = max(0, m.start() - ctx), min(len(txt), m.end() + ctx)
            print("  ..." + txt[a:b] + "...")


if __name__ == "__main__":
    main()
