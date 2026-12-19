# reviews/paper_versions/trace.py
"""Check the two adult overlap panels against archived runs and actual SVG marks."""
import argparse
import csv
from hashlib import sha256
import json
from math import isclose, sqrt
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as xml
from zipfile import ZipFile

import matplotlib as mpl


def csv_rows(path):
    with path.open(newline='', encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))


def emit(path, rows):
    with path.open('w', newline='') as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0].keys(), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def fill(el):
    return re.search(r'fill: (#[a-f0-9]{6})', el.get('style')).group(1)


def verify_svg(svg, rows, scale):
    doc = xml.parse(svg)
    print(svg.name, doc.find('.//{*}date').text)
    radii = {p.get('id'): float(p.get('d').split()[2])
             for p in doc.iterfind('.//{*}path') if p.get('d', '').startswith('M 0 ') and p.get('id')}
    labels = [[t.text for t in a.iterfind('.//{*}text')]
              for a in doc.iterfind('.//{*}g') if a.get('id') in ('axes_1', 'axes_2')]
    nr = len(set(r['row'] for r in rows if r['block'] == 'marks'))
    cols, ylabels = labels[0][:-nr], labels[0][-nr:] + labels[1]
    cells, dots = {}, {}
    for g in doc.iterfind('.//{*}g'):
        name = g.get('id', '')
        if name.startswith('PathCollection_'):
            use = g.find('.//{*}use')
            key = (float(use.get('x')), float(use.get('y')))
            assert key not in dots
            dots[key] = (fill(use), radii[use.get('{http://www.w3.org/1999/xlink}href')[1:]])
        if name.startswith('patch_'):
            p = g.find('{*}path')
            if p is None or 'stroke-width: 0.6' not in p.get('style', '') or not p.get('clip-path'):
                continue
            coords = [float(x) for x in re.findall(r'[-.0-9]+', p.get('d'))]
            corners = list(zip(coords[::2], coords[1::2]))
            assert len(corners) == 4
            cells[tuple(sum(v) / 4 for v in zip(*corners))] = fill(p)
    xs = sorted({x for x, y in dots})
    ys = sorted({y for x, y in dots})
    assert (len(xs), len(ys), len(cells), len(dots)) == (len(cols), len(ylabels), len(rows), len(rows))
    for r in rows:
        key = (xs[cols.index(r['col'])], ys[ylabels.index(r['row'])])
        color, radius = dots[key]
        bg, = [v for (x, y), v in cells.items() if max(abs(x-key[0]), abs(y-key[1])) < 2e-6]
        pct = 100 * int(r['observed']) / int(r['n_query'])
        assert isclose(pct, float(r['pct_in_region']), abs_tol=1e-10)
        assert isclose(2*radius, sqrt(scale*pct + 4), abs_tol=1.01e-6)
        expected = mpl.colors.to_hex(mpl.colormaps['RdBu_r'](max(0., min(1., (float(r['log2OR'])+3)/6))))
        assert color == expected, (r, color, expected)
        assert (bg == '#f4c7c9') == (float(r['padj']) >= 0.05) == (r['sig'] == 'False')
        yield {'svg_dot': color, 'svg_background': bg, 'svg_radius_pt': radius}


def same(source, row, keys):
    return all(k in source and isclose(float(source[k]), float(row[k]), rel_tol=1e-12, abs_tol=1e-13)
               for k in keys)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path('/data2/rs_256'))
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument('--scratch', type=Path, required=True)
    args = parser.parse_args()
    runs, paper = args.root/'workdir/overlap/runs', args.root/'hic/cool/paper'
    print(sys.version, 'matplotlib', mpl.__version__)
    combined = sorted(runs.rglob('*combined*.csv'))
    print('Combined run tables screened', len(combined))
    versions = {p: csv_rows(p) for p in combined}
    outputs, candidates, manifest = [], [], []
    for panel, plot, scale, count in [('1C', 5, 3.2, 68), ('2E', 9, 2.6, 42)]:
        folder, = paper.glob(f'Figure{panel[0]}_*')
        stem = f'F{panel}_overlap_enrichment'
        panel_file = folder/'results'/f'{stem}.csv'
        svg = folder/'figures'/f'{stem}.svg'
        notebook = folder/f'Figure{panel[0]}_plot.ipynb'
        cells = json.loads(notebook.read_text())['cells']
        source = ''.join(cells[plot]['source'])
        assert all(needle in source for needle in (panel_file.name, 'save(fig, "'+stem+'"', f'{scale} * pct + 4'))
        data = csv_rows(panel_file)
        assert len(data) == count
        mapping = {(r['query'], r['target']): r for r in data}
        assert len(mapping) == count
        keys = ['n_query', 'observed', 'log2OR', 'z', 'padj'] + (['log2FE'] if panel == '1C' else [])
        for p, records in versions.items():
            matched = [(r, mapping[(r['QuerySet'], r['TargetSet'])]) for r in records
                       if (r.get('QuerySet'), r.get('TargetSet')) in mapping]
            if matched:
                candidates.append(dict(panel=panel, file=str(p.relative_to(runs)), total_rows=len(records),
                                       same_pair=len(matched),
                                       same_observed=sum(same(a,b,['observed']) for a,b in matched),
                                       same_logOR=sum(same(a,b,['log2OR']) for a,b in matched),
                                       same_z_padj=sum(same(a,b,['z','padj']) for a,b in matched),
                                       all_numeric_fields=sum(same(a,b,keys) for a,b in matched)))
        staged = {}
        for p in sorted((folder/'results'/f'panel{panel[1]}_overlap').glob('*combined*.csv')):
            twins = [str(q.relative_to(runs)) for q in combined if q.read_bytes() == p.read_bytes()]
            assert twins, p
            print(p.name, twins)
            if 'summit' not in p.name:
                for r in csv_rows(p):
                    key = (r['QuerySet'], r['TargetSet'])
                    assert key not in staged
                    staged[key] = (p.name, r)
        for r, appearance in zip(data, verify_svg(svg, data, scale), strict=True):
            p, raw = staged[(r['query'], r['target'])]
            assert same(raw, r, keys)
            outputs.append(dict(panel=panel, staged=p, query=r['query'], target=r['target'], n_query=r['n_query'],
                                observed=r['observed'], n_universe=raw.get('n_universe', ''), log2OR=r['log2OR'],
                                z=r['z'], padj=r['padj'], log2OE_perm=raw.get('log2OE_perm',''), **appearance))
        print('Cells verified', len(data), 'pink', sum(r['sig']=='False' for r in data))
        for p in [panel_file, svg, notebook, *sorted((folder/'scripts'/f'panel{panel[1]}_overlap').glob('*')),
                  *sorted((folder/'results'/f'panel{panel[1]}_overlap').glob('*combined*.csv'))]:
            twins = [q for q in (combined if p.suffix == '.csv' else runs.parent.rglob(p.name))
                     if q.read_bytes() == p.read_bytes()]
            manifest.append(dict(file=str(p.relative_to(paper)), sha256=sha256(p.read_bytes()).hexdigest(),
                                 identical_in_overlap='|'.join(str(q.relative_to(runs.parent)) for q in twins)))
    emit(args.out/'svg_matches.tsv', outputs)
    emit(args.out/'candidate_runs.tsv', candidates)
    emit(args.out/'copies.tsv', manifest)
    full = {(r['query'],r['target']): r for r in outputs if r['log2OE_perm']}
    print('Spatial sign differences', sum(float(r['z'])*float(r['log2OR']) < 0 for r in full.values()), '/', len(full))
    tests = csv_rows(runs/'261101_HM_in_loops/validation_permtest/permTest_validation.csv')
    for t in tests:
        r = full[(t['QuerySet'], t['TargetSet'])]
        assert same(t, r, ['observed']) and float(t['z_permTest'])*float(r['z']) > 0
    print('Matching counts and directions in permTest checks', len(tests))
    with ZipFile(paper/'Figures.docx') as doc:
        print('Assembled DOCX modified', xml.fromstring(doc.read('docProps/core.xml')).find('{*}modified').text)
        for idx in [1,2]:
            emf = doc.read(f'word/media/image{idx}.emf')
            first, last = emf.index(b'%PDF'), emf.rindex(b'%%EOF') + 5
            pdf = emf[first:last]
            print('Embedded PDF', idx, len(pdf), sha256(pdf).hexdigest())
            (args.scratch/f'image{idx}.pdf').write_bytes(pdf)


if __name__ == '__main__':
    main()
