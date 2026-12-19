# research/reviews/opus_audit/docfix/verify/code/check_factcheck.py
"""Check that factcheck.tsv replacements located in the ub_composition README (U) and
REPRODUCE (P) were applied, and screen report-only (R) rows whose stale text might also
sit in the README.

For every row with a replacement:
  - new_present: the replacement (or each quoted part for multi-part rows) occurs in the
    target file after normalizing dashes, minus signs, quotes and whitespace;
  - best_old: the README sentence most similar to the original statement (difflib ratio),
    to find stale wording that survived.
Usage: python -I check_factcheck.py FACTCHECK.tsv README.md REPRODUCE.md OUT.tsv
"""
import csv, re, sys, difflib

def norm(s):
    s = s.replace('\u2212', '-').replace('\u2013', '-').replace('\u2014', '-')
    s = s.replace('\u2019', "'").replace('\u2018', "'").replace('\u201c', '"').replace('\u201d', '"')
    s = s.replace('\u00a0', ' ')
    s = re.sub(r'\s+', ' ', s)
    return s.strip()

def sentences(text):
    text = norm(text)
    return [x.strip() for x in re.split(r'(?<=[.;:])\s+|\n', text) if len(x.strip()) > 15]

def main():
    fc, readme, repro, out = sys.argv[1:5]
    rows = list(csv.DictReader(open(fc, encoding='utf-8'), delimiter='\t'))
    U = norm(open(readme, encoding='utf-8').read())
    P = norm(open(repro, encoding='utf-8').read())
    Usent = sentences(open(readme, encoding='utf-8').read())
    res = []
    for i, r in enumerate(rows, 1):
        rep = r['replacement'].strip()
        if not rep:
            continue
        loc = r['location']
        targets = []
        if 'U l' in loc: targets.append('U')
        if 'P l' in loc: targets.append('P')
        # multi-part replacement: 'U l.4: "..." P l.2: "..."'
        parts = re.findall(r'(U|P) l\.\d+: "([^"]+)"', rep)
        checks = parts if parts else [(t, rep) for t in targets] if targets else [('U', rep)]
        for tgt, text in checks:
            hay = U if tgt == 'U' else P
            t = norm(text)
            present = t in hay
            if not present:
                # strip a leading table pipe or list number and trailing period
                t2 = re.sub(r'^(\|\s*|\d+\.\s*)', '', t).rstrip('.|').strip()
                present = t2 in hay
            sm = max(((difflib.SequenceMatcher(None, norm(r['statement']), s).ratio(), s) for s in Usent), default=(0, ''))
            res.append(dict(row=i, location=loc, target=tgt, in_scope='yes' if targets else 'no (R only)',
                            new_present=present, best_old_ratio=round(sm[0], 3), best_old_sentence=sm[1][:200],
                            statement=r['statement'][:200], replacement=text[:200]))
    with open(out, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0].keys()), delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(res)
    for x in res:
        if x['in_scope'] == 'yes':
            print(f"row {x['row']:>3} {x['target']} new_present={x['new_present']}  | {x['replacement'][:90]}")
    print('--- R-only rows with replacements: new text present in README? and most similar README sentence to the old statement')
    for x in res:
        if x['in_scope'] != 'yes':
            print(f"row {x['row']:>3} newInU={x['new_present']!s:5} old~{x['best_old_ratio']:.2f} | OLD: {x['statement'][:80]} || U: {x['best_old_sentence'][:90]}")

if __name__ == '__main__':
    main()
