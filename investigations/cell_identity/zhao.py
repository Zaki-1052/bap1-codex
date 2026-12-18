# investigations/cell_identity/zhao.py
"""Read-only check of a specified subset of completed public Zhao alignments."""
from reference import HERE,OUT,save
import pandas as pd
import sys
z=HERE.parent/'perturbation_rna/results'
metadata=pd.read_table(z/'sample_manifest.tsv').set_index('run_accession')
j=pd.read_table(OUT/'adult_junctions.tsv').dropna(subset=['transcripts'])
junctions=j[['intron_start','intron_end']].drop_duplicates().sort_values(['intron_start','intron_end'])
assert len(junctions)==6
if sys.argv[1:]==['all']:runs=metadata.index.tolist()
else:runs=sys.argv[1:]
assert runs and len(set(runs))==len(runs)
rows=[]
for run in runs:
    p=z/'star'/run
    assert (p/'complete.json').is_file(),run
    reads=pd.read_table(p/'ReadsPerGene.out.tab',index_col=0,header=None)
    a=reads.loc['ENSMUSG00000032446.14']
    sj=pd.read_table(p/'SJ.out.tab',header=None)
    sj=sj.loc[sj[0].eq('chr9')&sj[3].eq(1)].set_index([1,2])
    sample=metadata.loc[run]
    r=dict(run=run,sample=sample['sample'],title=sample.title,assay=sample.assay,
           condition=sample.condition,unstranded=a[1],first=a[2],second=a[3])
    for i,(x,y) in enumerate(junctions.values):
        r[f'J{i+1}']=sj.loc[(x+1,y),6] if (x+1,y) in sj.index else 0
    rows.append(r)
tab=pd.DataFrame(rows)
print(tab.to_string(index=False))
save(tab,'zhao_complete.tsv' if sys.argv[1:]==['all'] else 'zhao_subset.tsv')
