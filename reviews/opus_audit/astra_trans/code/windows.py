# research/reviews/opus_audit/astra_trans/code/windows.py
"""Independent parse of the Zhao et al. 2026 enhancer-dense (Fig. 4e) and
gene-dense (Extended Data Fig. 7e) contact windows from the publisher source
workbooks, with blacklist flags. Written for the Opus audit of Astra's trans
contact estimate; does not import any Astra code.

Output: windows.tsv (one row per published window) in the results folder.
"""
import hashlib, sys
from pathlib import Path
import numpy as np, pandas as pd

DL = Path('/data2/codex/work/downloads/nuclear')
OUT = Path(sys.argv[1])
SOURCES = {
    'enh': (DL / '41556_2026_2043_MOESM4_ESM.xlsx', 'Fig. 4e', 195, 105000),
    'gene': (DL / '41556_2026_2043_MOESM5_ESM.xlsx', 'Extended Data Fig. 7e', 261, 100000),
}
CRE = Path('/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed')
MERGED_BL = Path('/data2/codex/repos/mariner_hi-c/abc/reference/mm10_merged_blacklist.bed')
ENCODE_BL = Path('/data2/rs_256/hic/cool/mariner_hi-c/tads/mm10-blacklist.v2.bed')
AUTO = [f'chr{i}' for i in range(1, 20)]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def bed(p):
    b = pd.read_csv(p, sep='\t', header=None, usecols=[0, 1, 2], names=['chrom', 'start', 'end'])
    return b


def overlaps(df, b):
    """True where a half-open interval in df overlaps any half-open interval in b."""
    hit = np.zeros(len(df), bool)
    for c, g in b.groupby('chrom'):
        m = (df.chrom == c).to_numpy()
        if not m.any():
            continue
        s = df.start.to_numpy()[m][:, None]
        e = df.end.to_numpy()[m][:, None]
        hit[m] = ((s < g.end.to_numpy()[None, :]) & (e > g.start.to_numpy()[None, :])).any(axis=1)
    return hit


def parse(name):
    path, sheet, n, width = SOURCES[name]
    s = pd.read_excel(path, sheet_name=sheet, header=None)
    hdr = s.iloc[2, 1]
    assert hdr in ('enhancer-dense regions', 'gene-dense regions'), hdr
    t = s.iloc[3:, 1:4].dropna(how='all').copy()
    t.columns = ['chrom', 'start', 'end']
    # the right-hand block repeats the coordinates; require identity
    r = s.iloc[3:, 11:14].dropna(how='all').copy()
    r.columns = ['chrom', 'start', 'end']
    assert (t.values == r.values).all(), 'left/right coordinate blocks differ'
    t['start'] = t.start.astype(float)
    t['end'] = t.end.astype(float)
    assert (t.start == t.start.round()).all() and (t.end == t.end.round()).all()
    t = t.astype({'start': 'int64', 'end': 'int64'})
    assert len(t) == n, (name, len(t))
    assert (t.end - t.start == width).all()
    assert not t.duplicated(['chrom', 'start', 'end']).any()
    t['panel'] = name
    t['row'] = np.arange(len(t)) + 4  # 1-based spreadsheet row
    return t.reset_index(drop=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    frames = [parse(k) for k in SOURCES]
    w = pd.concat(frames, ignore_index=True)
    w['autosomal'] = w.chrom.isin(AUTO)
    w['cre'] = overlaps(w, bed(CRE))
    w['merged_blacklist'] = overlaps(w, bed(MERGED_BL))
    w['encode_v2'] = overlaps(w, bed(ENCODE_BL))
    w.to_csv(OUT / 'windows.tsv', sep='\t', index=False)
    for k, g in w.groupby('panel'):
        print(k, 'n', len(g), 'autosomal', int(g.autosomal.sum()), 'chrom set', sorted(g.chrom.unique()),
              'cre', int(g.cre.sum()), 'merged_blacklist', int(g.merged_blacklist.sum()),
              'encode_v2', int(g.encode_v2.sum()), 'span_bp', int((g.end - g.start).sum()))
        # adjacency / overlap among windows of the same panel
        g = g.sort_values(['chrom', 'start'])
        touch = ((g.chrom == g.chrom.shift()) & (g.start <= g.end.shift())).sum()
        over = ((g.chrom == g.chrom.shift()) & (g.start < g.end.shift())).sum()
        print('  touching-or-overlapping consecutive pairs', int(touch), 'strictly overlapping', int(over))
    for p in [SOURCES['enh'][0], SOURCES['gene'][0], CRE, MERGED_BL, ENCODE_BL]:
        print('sha256', sha(p), p)


if __name__ == '__main__':
    main()
