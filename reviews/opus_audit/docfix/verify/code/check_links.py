# research/reviews/opus_audit/docfix/verify/code/check_links.py
"""Resolve every relative Markdown link, image and anchor in the files edited by docfix.

Usage: python -I check_links.py OUT.tsv FILE.md [FILE.md ...]
Anchors use the GitHub rule: lowercase, drop characters other than letters, digits,
spaces, hyphens and underscores, spaces -> hyphens, duplicate slugs get -1, -2, ...
Links inside fenced code blocks are skipped. External (http, https, mailto) links are
listed but not fetched.
"""
import re, sys, os, csv, unicodedata

LINK = re.compile(r'!?\[(?:[^\[\]]|\[[^\]]*\])*\]\(([^()\s]+(?:\([^()]*\))?[^()\s]*)\)')

def slugify(text):
    text = re.sub(r'`', '', text)
    text = re.sub(r'\[([^\]]*)\]\([^)]*\)', r'\1', text)  # link text only
    text = text.strip().lower()
    out = []
    for ch in text:
        cat = unicodedata.category(ch)
        if ch in ' -_' or cat[0] in 'LN':
            out.append(ch)
    return ''.join(out).replace(' ', '-')

def anchors(path):
    seen, result = {}, set()
    in_code = False
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if line.lstrip().startswith('```'):
                in_code = not in_code
                continue
            if in_code:
                continue
            m = re.match(r'^(#{1,6})\s+(.*?)\s*#*\s*$', line)
            if m:
                s = slugify(m.group(2))
                n = seen.get(s, 0)
                result.add(s if n == 0 else f'{s}-{n}')
                seen[s] = n + 1
            for a in re.findall(r'<a\s+(?:name|id)="([^"]+)"', line):
                result.add(a)
    return result

def links(path):
    in_code = False
    with open(path, encoding='utf-8') as fh:
        for lineno, line in enumerate(fh, 1):
            if line.lstrip().startswith('```'):
                in_code = not in_code
                continue
            if in_code:
                continue
            for m in LINK.finditer(line):
                yield lineno, m.group(1)

def main():
    out, files = sys.argv[1], sys.argv[2:]
    rows, bad = [], 0
    for f in files:
        base = os.path.dirname(os.path.abspath(f))
        for lineno, target in links(f):
            if re.match(r'^(https?|mailto):', target):
                rows.append((f, lineno, target, 'external', 'not fetched'))
                continue
            path, _, frag = target.partition('#')
            full = os.path.normpath(os.path.join(base, path)) if path else os.path.abspath(f)
            if not os.path.exists(full):
                status, note = 'MISSING', full
            elif frag:
                if os.path.isdir(full) or not full.endswith('.md'):
                    status, note = 'anchor-on-non-md', full
                else:
                    ok = frag in anchors(full)
                    status, note = ('ok-anchor' if ok else 'BAD-ANCHOR'), full + '#' + frag
            else:
                status, note = 'ok', full
            if status in ('MISSING', 'BAD-ANCHOR', 'anchor-on-non-md'):
                bad += 1
            rows.append((f, lineno, target, status, note))
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['file', 'line', 'target', 'status', 'resolved'])
        w.writerows(rows)
    from collections import Counter
    for f in files:
        c = Counter(r[3] for r in rows if r[0] == f)
        print(f, dict(c))
    print('problems:', bad)
    for r in rows:
        if r[3] in ('MISSING', 'BAD-ANCHOR', 'anchor-on-non-md'):
            print('  ', r)

if __name__ == '__main__':
    main()
