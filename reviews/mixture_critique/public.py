# reviews/mixture_critique/public.py
"""Search public ENA metadata for mouse bisulfite reference datasets."""
import os
from pathlib import Path
import io
from urllib.request import urlopen
from urllib.parse import urlencode
import pandas as pd

base = "https://www.ebi.ac.uk/ena/portal/api/search"
queries = {"bisulfite":'library_strategy="Bisulfite-Seq"',
           "other":'(library_strategy="OTHER" OR library_strategy="WGS") AND '+
                   '(study_title="*methyla*" OR study_title="*methylom*" OR experiment_title="*methyla*" OR experiment_title="*methylom*")'}
output = Path(os.environ["REVIEW"]) / 'results'
for key, query in queries.items():
    names = ["study_title","sample_title","experiment_title","tissue_type","sample_description"]
    terms = ["cerebell", "granule", "medulloblas"]
    match = " OR ".join(f'{k}="*{t}*"' for k in names for t in terms)
    phrase = 'tax_tree(10090) AND '+query+' AND ('+match+')'
    fields = ['study_accession','run_accession','study_title','sample_title','experiment_title','tissue_type','library_strategy','first_public']
    url = base+'?'+urlencode(dict(result='read_run',query=phrase,fields=','.join(fields),limit=0,format='tsv'))
    print(url,flush=True)
    with urlopen(url,timeout=90) as f:
        txt = f.read(15_000_000)
        assert len(txt) < 15_000_000
    meta = pd.read_csv(io.BytesIO(txt), sep='\t')
    assert set(meta.columns)==set(fields)
    index = meta.groupby(['study_accession','study_title','library_strategy'],as_index=False).agg(
        n=('run_accession','size'),example=('run_accession','first'),released=('first_public','min'))
    index.to_csv(output/f'ena_{key}.tsv',sep='\t',index=False)
    print(index.to_string(index=False),flush=True)
    meta.to_csv(Path(os.environ['TMPDIR'])/f'{key}.tsv',sep='\t',index=False)
