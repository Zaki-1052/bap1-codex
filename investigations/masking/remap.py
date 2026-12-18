# investigations/masking/remap.py
"""Repeat the original genomic read analysis, changing only the genome index and output paths."""
import sys,shutil,json,subprocess
from argparse import ArgumentParser
from audit_reference import *

sys.path.insert(0,str(R/'investigations/fragments'))
import align

RECORD=R/'investigations/fragments/results'
META=RECORD/'public_metadata.tsv'
REFERENCE=DIR/'mm10'
ARCHIVE=TAB/'full'
TARGET=KEEP/'fragments'
TEMP=W/'scratch/masking/fragments'
ORIGINAL=align.RET
N_EXPECTED={'H3K27ac_late':10,'H2AK119ub_late':12,'H3K27ac_early':8,'H2AK119ub_early':8}


def space():
    # At most one new library's extraction and public mate files per process.
    remaining=shutil.disk_usage(W).free/1024**3
    if remaining<62:raise RuntimeError(f'Inspect free space before staging reads ({remaining:.2f} GiB)')
    return remaining


def setup():
    for d in (ARCHIVE,TARGET,TEMP):d.mkdir(exist_ok=True,parents=True)
    assert TEMP.resolve().is_relative_to((W/'scratch/masking').resolve())
    assert TARGET.resolve().is_relative_to(KEEP.resolve()) and TARGET.resolve()!=ORIGINAL.resolve()
    assert ARCHIVE.resolve()!=RECORD.resolve()
    matched=read(TAB/'unmasked_index.tsv')
    assert matched.match.all() and matched.chrom.nunique()==66 and len(matched)==66
    idx=read(TAB/'index_files.tsv')
    # The full source and output hashes were verified in the separate index audit.
    assert len(idx)==8 and idx.archive_sha.nunique()==1
    assert all((DIR/r.name).stat().st_size==r.bytes for r in idx.itertuples())
    binary=ORIGINAL/'pairs'
    if not (TARGET/'pairs').is_file():
        shutil.copy2(binary,TARGET/'pairs')
    assert hash_file(TARGET/'pairs')==hash_file(binary)
    # Use the existing processing functions unchanged in a separate process. All mutable
    # files and the completed-library checks are isolated from the lab-reference run.
    align.INDEX=REFERENCE
    align.DATA=ARCHIVE
    align.RET=TARGET
    align.TEMP=TEMP
    align.free=space
    spec=dict(archive_sha=idx.archive_sha.unique().item(),binary=hash_file(binary),index=str(REFERENCE),
              mapper=hash_file(align.BIN/'bowtie2-align-s'),engine=hash_file(Path(align.__file__)),
              metadata=hash_file(META),fastp=hash_file(align.BIN/'fastp'))
    out=ARCHIVE/'implementation.json'
    if not out.exists():align.save(out,spec)
    assert spec==json.loads(out.read_text())
    align.log(spec)


def validate(r):
    name=r.run_accession
    completed=json.loads((ARCHIVE/(name+'_complete.json')).read_text())
    t=json.loads((ARCHIVE/(name+'_trim.json')).read_text())
    assert completed['label']==r.public_name and completed['all_pairs']==t['filtered_pairs']
    assert completed['sha256']==hash_file(TARGET/(name+'.parquet'))
    path=RECORD/(name+'_trim.json')
    if not path.exists():
        # Some stages used only historical alignment files originally.
        assert '_early_' in r.xml_title
        return dict(accession=name,perfect_filtered_match='not_available',paired=r.spots,after=t['filtered_pairs'])
    first=json.loads(path.read_text())
    for key in ['total_pairs','route','filtered_pairs','summary','filtering']:
        if first[key]!=t[key]:raise ValueError((name,'Input QC mismatch',key))
    same=first['hashes']==t['hashes']
    record=dict(accession=name,perfect_filtered_match=same,paired=r.spots,after=t['filtered_pairs'],
                n_trim_equal=sum(first['hashes'].get(k)==v for k,v in t['hashes'].items()),n_trim=len(t['hashes']))
    align.log('alignment input comparison',record)
    return record


def main():
    parser=ArgumentParser()
    parser.add_argument('assay',choices=N_EXPECTED)
    parser.add_argument('--threads',type=int,required=True)
    parser.add_argument('--accessions',nargs='+')
    args=parser.parse_args()
    assert 4<=args.threads<=16 and sys.byteorder=='little'
    setup()
    for program in ['bowtie2','fastp']:
        subprocess.run(align.command([align.BIN/program,'--version']),check=True)
    meta=read(META)
    records=meta[meta.xml_title.str.startswith(args.assay+'_')].copy()
    assert len(records)==N_EXPECTED[args.assay] and records.run_accession.is_unique
    records['rep']=records.public_name.str[-1].astype(int)
    records['gt']=records.xml_title.str.endswith('_mutant').astype(int)
    records['archive']=records.url1.isna().astype(int)
    a=records.sort_values(['archive','rep','gt'])
    if args.accessions:
        a=a[a.run_accession.isin(args.accessions)]
        assert len(a)==len(args.accessions) and set(a.run_accession)==set(args.accessions)
    result=[]
    for row in a.itertuples():
        align.collect(row,args.threads)
        outcome=validate(row)
        result.append(outcome)
        align.save(ARCHIVE/f'{row.run_accession}_mates.json',outcome)
    if not args.accessions:write(pd.DataFrame(result),TAB/f'{args.assay}_checks.tsv')
    align.log('finished full reference',args.assay,len(result))


if __name__=='__main__':main()
