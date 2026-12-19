# investigations/polycomb/code/takei_sources.py
"""Retrieve ensemble profiles, locus assignments and imaging controls from the authors' public repository."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import quote

import pandas as pd
import requests

from helpers import TAB, hash_file, read, write
from takei_index import REPO, STUDY, COMMIT, available

ENSEMBLE='data/cerebellum/IF_ensemble'
ANNOT='data/annotation'
TISSUE='data/cerebellum'
EXP='data/experimental-resource'
NAMES=['Granule','Purkinje','Bergmann','MLI1','MLI2+PLI']
CLUSTERS=['0+1','2','4','6+11','7']
AUTHOR='scripts/downstream_analysis'

REF={
    'granule.csv':f'{ENSEMBLE}_fraction/070224_IF_markers_frac_thresh1.5_200kb_binned_Granule.csv',
    'annotation.csv':f'{ANNOT}/LC1-100k-25kb-100kb-200kb-paint-mm10-annotation.csv',
    'bin_metadata.csv':f'{ANNOT}/LC1-100k-09022022-mm10-200kb-meta.csv',
    'locus_metadata.csv':f'{ANNOT}/LC1-100k-09022022-mm10-25kb-meta.csv',
    'clustering.csv':f'{TISSUE}/clustering/100k-002-001-cerebellum_mRNA_cluster_nuc_vol_filtered.csv',
    'imaging.xlsx':f'{EXP}/sequential immunofluorescence/cerebellum-replicate1-IF-DNAFISH-imaging-order.xlsx',
    'validation.md':f'{EXP}/validation-experiment/Readme.md',
    'validation_median.csv':f'{EXP}/validation-experiment/mouse-cerebellum-validation-median-Z-score-results.csv',
    'long_gene.ipynb':f'{AUTHOR}/Long_gene_polII_rna_intron.ipynb',
    'compartment.ipynb':f'{AUTHOR}/IF_based_AB_compartment_calculation.ipynb',
    'peaks.ipynb':f'{AUTHOR}/Peak_correlation.ipynb',
    'peak_detection.source':f'{AUTHOR}/peak_detection.py',
    'rna_spatial.ipynb':f'{AUTHOR}/PolII_spk_differential_association.ipynb',
}
for label in NAMES[1:]:
    REF[label.lower()+'.csv']=f'{ENSEMBLE}_fraction/070224_IF_markers_frac_thresh1.5_200kb_binned_{label}.csv'
for name in CLUSTERS:
    REF['leiden_'+name+'.csv']=f'{ENSEMBLE}/IF_markers_median_200kb_binned_cerebellum_leiden_{name}.csv'
for label in NAMES:
    REF['edge_'+label.lower()+'.csv']=f'{ENSEMBLE}_fraction/{label}_by_frac_n_per_dist(um)_200kb.csv'


def commitment():
    source=available(f'https://api.github.com/repos/{REPO}/commits/{COMMIT}','commit.json')
    assert source['sha']==COMMIT
    tree=source['commit']['tree']['sha']
    root=available(f'https://api.github.com/repos/{REPO}/git/trees/{tree}?recursive=1','root.json')
    first=json.loads((STUDY/'tree.json').read_text())
    assert first['sha']==COMMIT and tree==root['sha'] and not root['truncated']
    assert first['tree']==root['tree']
    print('commit',source['sha'],flush=True)
    return source['sha']


def obtain(path,destination,commit,listing):
    target=STUDY/destination
    rel=quote(path,safe='/')
    raw=f'https://raw.githubusercontent.com/{REPO}/{commit}/{rel}'
    size=listing['size'].at[path]
    sha=listing.at[path,'sha']
    pointer=target.with_suffix(target.suffix+'.git')
    if not pointer.exists():
        result=requests.get(raw,timeout=(20,100))
        print(raw,result.status_code,len(result.content),flush=True)
        result.raise_for_status()
        block=result.content
    else:
        block=pointer.read_bytes()
    assert len(block)==size and hashlib.sha1(b'blob '+str(size).encode()+b'\x00'+block).hexdigest()==sha
    if block.startswith(b'version https://git-lfs.github.com/spec/v1'):
        if not pointer.exists():
            pointer.write_bytes(block)
        oid=re.search(r'oid sha256:([0-9a-f]{64})',block.decode())[1]
        expected=int(re.search(r'size (\d+)',block.decode())[1])
        assert expected<50*1024**2
        url=f'https://media.githubusercontent.com/media/{REPO}/{commit}/{rel}'
        if not target.exists():
            reply=requests.get(url,timeout=(30,240))
            print(url,reply.status_code,len(reply.content),flush=True)
            reply.raise_for_status()
            assert len(reply.content)==expected and hashlib.sha256(reply.content).hexdigest()==oid
            target.write_bytes(reply.content)
    else:
        url=raw
        expected=len(block)
        oid=hashlib.sha256(block).hexdigest()
        if not target.exists():
            target.write_bytes(block)
    assert target.stat().st_size==expected and hash_file(target)==oid
    return dict(commit=commit,source_path=path,git_sha=sha,raw_url=raw,download=url,file=destination,
                bytes=expected,sha256=oid)


def download():
    sha=commitment()
    index=read(TAB/'takei_tree.tsv').set_index('path',verify_integrity=True)
    assert set(REF.values())<=set(index.index),set(REF.values())-set(index.index)
    proof=[]
    for name,path in REF.items():
        proof.append(obtain(path,name,sha,index))
    data=pd.DataFrame(proof)
    print(data[['file','bytes','sha256']].to_string(index=False))
    write(data,TAB/'takei_sources.tsv')


if __name__=='__main__':
    download()
