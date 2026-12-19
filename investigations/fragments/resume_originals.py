# investigations/fragments/resume_originals.py
"""Run the historical-reference engine unchanged on two bounded original FASTQ pairs."""
import sys
import align

def reserve():
    space=align.shutil.disk_usage(align.TEMP).free/1024**3
    # The two original compressed pairs are about 4 GiB each and run one at
    # a time. Their combined temporary space per library stays below 12 GiB.
    if space<65:raise RuntimeError(f'Inspect before staging the next library, {space:.2f} GiB')
    return space

if __name__=='__main__':
    ids=['SRR37101569','SRR37101563']
    meta=align.read(align.DATA/'public_metadata.tsv')
    s=meta[meta.run_accession.isin(ids)]
    assert len(s)==2 and s.url1.notna().all() and s.url2.notna().all()
    assert (s.size1+s.size2).max()<5.5*1024**3
    assert sys.argv[1:]==['--threads','5','--marks','H2AK119ub','--accessions',*ids]
    align.log('same align.py',align.hash_file(align.Path(align.__file__)),'original pairs only, 65 GiB start safeguard')
    align.free=reserve
    align.main()
