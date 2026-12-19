# reviews/audit_contacts/snapshot.py
"""Compare active shared Hi-C sources with archived manifests without modifying originals."""
import hashlib, json, os, shutil, sys
from pathlib import Path
from datetime import datetime, timezone
import pandas as pd

root = Path(__file__).resolve().parent
inv = root.parents[1] / 'investigations'
out = Path(sys.argv[1])
out.mkdir(exist_ok=False)
lab = Path(os.environ.get('LAB_RS','/data2/rs_256'))
cool = lab / 'hic/cool'
records = []
def digest(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def record(original, previous, destination=None):
    moved = original.replace('/cool/diffhic_troubleshoot/', '/cool/diffhic/diffhic_troubleshoot/')
    moved = moved.replace('/cool/megaenhancer_report/', '/cool/exploratory/megaenhancer_report/')
    source = lab / Path(moved).relative_to('/data2/rs_256')
    sha = digest(source)
    mtime = datetime.fromtimestamp(source.stat().st_mtime, tz=timezone.utc).isoformat()
    records.append([original, str(source), mtime, previous, sha, destination])
    if destination:
        shutil.copyfile(source, out / destination)
        assert digest(out / destination) == sha
    elif previous:
        assert sha == previous, source
    return source

contacts = pd.read_table(root/'archive/input_index.tsv')
assert len(contacts) == 249
panel = pd.read_table(root/'archive/panel_inputs.tsv')
print('Python',sys.version,'pandas',pd.__version__)
print('archived contact file entries',len(contacts))
for r in pd.concat([contacts, panel]).itertuples(index=False):
    if not r.path.startswith('/data2/rs_256/hic/'):
        continue
    p = Path(r.path)
    # Duplicating the original notebook would import embedded image and log data.
    if p.name == 'Figure4_plot.ipynb':
        source=record(r.path, None)
        records[-1][3]=r.sha256
        cells = json.loads(source.read_text())['cells']
        plot = [(i,''.join(x['source'])) for i,x in enumerate(cells) if 'F4G_k27me3' in ''.join(x['source'])]
        assert len(plot)==1
        i,code=plot[0]
        (out/'plot_cell.txt').write_text(f'# Figure4_plot.ipynb cell {i} (zero-based)\n'+code)
    elif p.name.startswith('F4G_') or p.name in ('stage_fig4_data.py', 'README.md'):
        # Store the generator as text, never execute against the laboratory directory.
        record(r.path, r.sha256, p.name+'.txt' if p.suffix in ('.py','.md') else p.name)
    elif r.bytes < 120_000_000 or p.name.endswith('.bed'):
        record(r.path, r.sha256)
    else:
        assert p.stat().st_size == r.bytes
record(str(cool/'paper/Figure4_development/figures/F4G_k27me3_pc1_by_cko_direction.png'), None, 'panel.png')
record(str(cool/'paper/Figure2_active_cis_loops/README.md'),None,'Figure2_README.md.txt')
f = pd.DataFrame(records, columns=['original_path','live_path','mtime_utc','archived_sha256','live_sha256','copy'])
f.to_csv(out/'verified.tsv',sep='\t',index=False)
print('rehashed',len(f),'relocated',sum(f.original_path!=f.live_path))
print(f.loc[f.live_sha256!=f.archived_sha256,['live_path','mtime_utc']].to_string(index=False))
z=pd.read_csv(next(out.glob('F4G*.csv')))
a=pd.read_table(root/'archive/direction_bins.tsv.gz')
s=z.merge(a,on=['timepoint','chrom','start','end'],how='outer',validate='1:1',indicator=True)
assert s._merge.eq('both').all() and len(s)==10233
for col in ['FDR','Fold','PC1_ctrl','n_peaks']:
    import numpy as np
    np.testing.assert_allclose(s[col+'_x'],s[col+'_y'],rtol=1e-9,atol=1e-12)
assert s.direction.isin(['up','down']).all() and s.direction.ne(s.source_direction).all()
assert s.direction.eq('up').equals(s.corrected_direction.eq('gain'))
summary=z.groupby(['timepoint','direction']).PC1_ctrl.agg(['size','median'])
print(summary)
summary.to_csv(out/'comparison.tsv',sep='\t')
