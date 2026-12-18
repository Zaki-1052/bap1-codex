# investigations/architecture/code/finalize.py
"""Label age fields consistently across assay families and verify provenance."""
from common import *
import importlib.metadata as md
import csv, datetime, re, gzip

def names():
    # P13 is the internal position of the early contrast. It would be
    # misleading to export that string for early DNA and RNA experiments.
    files=['omics_effects','identity','matched_effects','label_permutations','correlations','epoch_difference',
           'cross_time','arms','reselected','within_regions','boundary_molecular','epochs','chd4_dnase_effects','joint','joint_sensitivity','decile_effects']
    for name in files:
        f=OUT/(name+'.tsv')
        with f.open() as src:
            original=list(csv.reader(src,delimiter='\t'))
        idx=[i for i,col in enumerate(original[0]) if col in ('contrast','time','test')]
        assert idx
        for line in original[1:]:
            for j in idx:
                if line[j]=='P13':line[j]='early'
        with f.open('w') as target:csv.writer(target,delimiter='\t',lineterminator='\n').writerows(original)
def identity(path,root):
    with path.open('rb') as f:
        digest=hashlib.file_digest(f,'sha256').hexdigest()
    return [str(path.relative_to(root)),path.stat().st_size,digest]
def manifest():
    print(datetime.datetime.now(datetime.timezone.utc),sys.version)
    for k in ('pandas','numpy','scipy','scikit-learn','bioframe','pyBigWig','openpyxl','pyarrow','h5py','requests','matplotlib'):
        print(k,md.version(k))
    src=[WORK/'retained/contacts'/x for x in ['pc1_bins.parquet','trans/replicates.parquet','multi25.parquet']]
    src+=list((WORK/'retained/contacts/band25').glob('*.npz'))
    src+=[WORK/'retained/cg'/(c+'.npz') for c in AUTOS]
    src+=[RESEARCH/'results/core'/x for x in ['genes.tsv.gz','ac.tsv.gz','atac.tsv.gz','islands.tsv.gz']]
    src+=[RESEARCH/'manifests'/x for x in ['chromatin_tracks.tsv','evoc_samples.tsv']]
    src+=[CR/x for x in ['switch_atlas.tsv','switch_RNA_sample_log2.tsv','rna_bin_counts.tsv.gz','rna_bin_libraries.tsv',
          'trans_reference.tsv.gz','trans_files.tsv','map_depth.tsv','map_files.tsv']]
    src+=[RESEARCH/'investigations/rna/tables'/x for x in ['adult_inferred_integer_counts.tsv','p12_tads_inferred_integer_counts.tsv','p12_tads_recovered_joint_library_factors.tsv']]
    src+=[D/f'NIHMS1985639-supplement-Table_S{k}.xlsx' for k in (2,4,6)]
    src+=[D/'GSE246785_mouse.cpg_b1m.color2.tar.gz',WORK/'reference_data/mm10.fa.fai']
    src+=[RESEARCH/'investigations/development/results/purkinje_files.tsv']
    header=['path','bytes','sha256']
    write(pd.DataFrame([identity(x,Path(os.environ['ASTRA_ROOT'])) for x in sorted(src)],columns=header),'inputs.tsv')
    write(pd.DataFrame([identity(x,W) for x in sorted(W.glob('*')) if x.is_file()],columns=header),'retained.tsv')
def verify():
    assert len(read('reference.tsv.gz').query('valid'))==1691
    assert len(read('matched.tsv.gz').query("form=='mid'"))==213
    q=read('matched_effects.tsv').query("mode=='value' & match=='mid' & contrast=='interaction'").set_index('assay')
    r=read('within_regions.tsv').query("mask=='all' & contrast=='interaction'").set_index('measure')
    for k in ('hmc','mc','total'):
        assert abs(r.loc[k,'estimate']-q.loc[k,'estimate'])<1.e-8
    files=[x for x in A.rglob('*') if x.is_file() and x.name not in ('verify.log','hashes.tsv')]
    rows=[identity(x,A) for x in sorted(files)]
    assert min(x[1] for x in rows)>0
    write(pd.DataFrame(rows,columns=['path','bytes','sha256']),'hashes.tsv')
    # Check relative local links in the review copy.
    for f in A.glob('*.md'):
        for target in re.findall(r'\]\(([^)]+)\)',f.read_text()):
            if '://' not in target and not target.startswith('#'):
                assert (f.parent/target.split('#')[0]).exists(),(str(f),target)
    print('Local link checks passed. Recorded files:',len(rows))
if __name__=='__main__':
    for key in sys.argv[1:]:
        {'names':names,'manifest':manifest,'verify':verify}[key]()
