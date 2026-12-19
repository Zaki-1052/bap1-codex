# investigations/polycomb/code/methyl_keys.py
"""Export the original four-group locus keys and pooled weights without rounding."""
import csv
import gzip
import hashlib
from math import fsum,isclose
import os
from pathlib import Path

BASE=Path(os.environ['PC'])/'results'
ARMS=['lowM_lowK','lowM_highK','highM_lowK','highM_highK']
SOURCES={}


def load(name):
    file=BASE/name
    with file.open('rb') as stream:
        SOURCES[name]=hashlib.file_digest(stream,'sha256').hexdigest()
    opener=gzip.open if file.suffix=='.gz' else open
    with opener(file,'rt') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))


def store(name,rows):
    with (BASE/name).open('w',newline='') as out:
        handle=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        handle.writeheader()
        handle.writerows(rows)


def run():
    regions=load('joint_sites_all.tsv.gz')
    by_site={r['landmark']:r for r in regions}
    genes=load('methyl_disjoint_genes.tsv')
    lookup={r['landmark']:r for r in genes}
    assert len(regions)==len(by_site)==4752 and len(genes)==len(lookup)==760
    assert set(lookup)<=set(by_site) and len({r['ensembl'] for r in genes})==760
    annotated=load('timing_genes.tsv.gz')
    for g in annotated:
        name=g['landmark']
        if name in lookup:
            assert g['ensembl']==lookup[name]['ensembl'] and g['id10']==lookup[name]['id10']
            assert g['chrom']==by_site[name]['chrom'] and g['center']==by_site[name]['center']
    for label,keys in [('main',by_site),('genes',lookup)]:
        weight=load('methyl_disjoint_'+label+'_weights.tsv.gz')
        rows=[r for r in weight if r['split']=='-1']
        assert len(rows)==len(keys) and len(weight)==len(keys)*9
        assert set(r['landmark'] for r in rows)==set(keys)
        assert all(r['used']=='288' for r in rows)
        assert all(isclose(fsum(float(r[k]) for r in rows),1.,abs_tol=1.e-10) for k in ARMS)
        result=[]
        for r in rows:
            site=r['landmark']
            member=by_site[site]
            x=int(member['center'])
            g=lookup.get(site,{})
            pos=dict(landmark=site,chrom=member['chrom'],start=x-2000,end=x+2001,center=x,
                     in_760=int(site in lookup),ensembl=g.get('ensembl','NA'),id10=g.get('id10','NA'),
                     gene=g.get('name','NA'),assignments=int(r['used']))
            result.append({**pos,**{k:r[k] for k in ARMS}})
        name='methyl_keys_'+label+'.tsv'
        store(name,result)
        back=load(name)
        assert len(back)==len(rows)
        assert all(all(a[k]==b[k] for k in ARMS+['landmark']) for a,b in zip(rows,back,strict=True))
        print(label,len(result),'on all 19 autosomes',len(set(r['chrom'] for r in result)),
              'positive counts',[sum(float(r[k])>0 for r in result) for k in ARMS],
              'ESS',[1./fsum(float(r[k])**2 for r in result) for k in ARMS])
    store('methyl_keys_sources.tsv',[dict(file=k,sha256=v) for k,v in SOURCES.items()])


if __name__=='__main__':
    run()

