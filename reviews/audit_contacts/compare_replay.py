# reviews/audit_contacts/compare_replay.py
"""Verify original and revised source labels by CSV hash without assuming a particular replay order."""
from pathlib import Path
import sys,pandas as pd

root=Path(__file__).resolve().parent
archive=root/'archive'
filename='F4G_k27me3_pc1_by_cko_direction.csv'
versions=pd.read_table(root/'live/verified.tsv')
published=versions.loc[versions.live_path.str.endswith('/'+filename)].iloc[0]
ref=pd.read_table(archive/'direction_summary.tsv')
def check(folder):
    folder=Path(folder)
    files=pd.read_table(folder/'direction_files.tsv')
    digest=files.loc[files.path.str.endswith('/'+filename),'sha256'].item()
    role={published.archived_sha256:'historical',published.live_sha256:'revised'}[digest]
    data=pd.read_table(folder/'direction_summary.tsv')
    expected=data.corrected_direction.map({'gain':'up','loss':'down'})
    if role=='historical':
        expected=expected.map({'up':'down','down':'up'})
    assert data.source_direction.equals(expected),folder
    pd.testing.assert_frame_equal(ref.drop(columns='source_direction'),data.drop(columns='source_direction'))
    print(role,digest,folder,len(data),'summary rows and labels verified')
if __name__=='__main__':
    check(archive)
    for folder in sys.argv[1:]:check(folder)
