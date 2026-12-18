# investigations/noncg/code/archive.py
"""Keep a small comparison record for the older analysis and installation."""
from pathlib import Path
import os
import pandas as pd
from pilot_extract import sha256,ROOT,OUT
HERE=OUT.parent
M=ROOT/'mariner_hi-c/biomodal'
E=ROOT/'emseq-repo'
D=M/'downstream'
files={
'CH_summary.txt':E/'results/03_differential/mch_analysis_summary.txt',
'CA_summary.txt':E/'results/ca/03_differential/mch_analysis_summary.txt',
'CH_source.R':E/'scripts/03_mch_differential.R',
'aggregate_source.R':E/'scripts/02_mch_aggregate_sample.R',
'CA_context_source.py':E/'scripts/ca/01_ca_filter.py',
'EM_software.txt':E/'logs/setup/install_packages.txt',
'EM_metadata.yaml':E/'samples.yaml',
'EM_spikes.txt':E/'samples.txt',
'EM_pilot.sb':M/'non_cg_analysis/bigwigs/emseq_noncg_to_bedgraph.sb',
'WGBS_pilot.sb':M/'non_cg_analysis/bigwigs/wgbs_noncg_to_bedgraph.sb',
'lab_pilot.md':ROOT/'lab_notes/wgbs-vs-emseq.md',
'CG_pooling.csv':M/'upstream/metadata.csv',
'GST_peak_classes.tsv':D/'plots/visualizations/tables/56_mecp2_peak_classification_summary.tsv',
'GST_peak_regression.tsv':D/'plots/visualizations/tables/56_mecp2_peak_regression.tsv',
'GST_models.tsv':D/'plots/visualizations/tables/62_model_comparison_summary.tsv',
'GST_variance.tsv':D/'plots/visualizations/tables/62_variance_partition.tsv',
'GST_dose_response.tsv':D/'plots/visualizations/tables/58_noncg_dose_response_up.tsv'}
for section in [56,58,62,86]:
    source,=list((D/'scripts/viz_sections').glob(f'section_{section}_*.R'))
    files[source.name]=source
dest=HERE/'records/legacy'
dest.mkdir(exist_ok=True)
rows=[]
for name,p in files.items():
    target=dest/(name+'.source')
    target.write_bytes(p.read_bytes())
    assert sha256(target)==sha256(p)
    rows.append(dict(archive=target.name,path=str(p),sha256=sha256(target)))
pd.DataFrame(rows).to_csv(dest/'sources.tsv',sep='\t',index=False)
print(len(rows),'archived lab records')
