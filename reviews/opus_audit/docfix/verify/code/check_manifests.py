# research/reviews/opus_audit/docfix/verify/code/check_manifests.py
"""Field counts, line endings and change scope for the two manifests edited by docfix.
Usage: python -I check_manifests.py CURRENT BEFORE [CURRENT BEFORE ...]"""
import sys, difflib
args = sys.argv[1:]
for cur, bef in zip(args[0::2], args[1::2]):
    raw = open(cur, 'rb').read()
    lines = raw.decode('utf-8').split('\n')
    final_nl = raw.endswith(b'\n')
    if final_nl: lines = lines[:-1]
    n = len(lines[0].split('\t'))
    bad = [(i + 1, len(l.split('\t'))) for i, l in enumerate(lines) if len(l.split('\t')) != n]
    empty = [i + 1 for i, l in enumerate(lines) if any(f.strip() == '' for f in l.split('\t'))]
    print(f"{cur}\n  header fields {n}; rows {len(lines)-1}; CR bytes {raw.count(b'\\r')}; final newline {final_nl}; "
          f"non-UTF8 none; rows with wrong field count {bad if bad else 'none'}; rows with an empty field {empty if empty else 'none'}")
    old = open(bef, encoding='utf-8').read().split('\n')
    if old and old[-1] == '': old = old[:-1]
    sm = difflib.SequenceMatcher(None, old, lines, autojunk=False)
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag != 'equal':
            print(f"  {tag}: before lines {i1+1}-{i2} -> current lines {j1+1}-{j2}")
            for l in lines[j1:j2]:
                print('     +', l.split('\t')[0], '|', len(l.split('\t')), 'fields')
