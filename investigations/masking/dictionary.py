# investigations/masking/dictionary.py
"""Check the UCSC index archive dictionary against the 66-contig BSgenome mm10 export."""
from audit_reference import *

with pysam.FastaFile(str(ALT)) as seq:
    rows=[]
    for line in (DIR/'mm10.dict').read_text().splitlines():
        if not line.startswith('@SQ'):continue
        attr=dict(field.split(':',1) for field in line.split('\t')[1:])
        chrom=attr['SN']
        assert chrom in seq.references and int(attr['LN'])==seq.get_reference_length(chrom)
        digest=hashlib.md5(seq.fetch(chrom).upper().encode()).hexdigest()
        rows.append(dict(chrom=chrom,dictionary_order=len(rows),lab_order=seq.references.index(chrom),length=int(attr['LN']),M5=attr['M5'],md5_bsgenome=digest,match=digest==attr['M5']))
    assert len(rows)==len(seq.references)==66 and len({r["chrom"] for r in rows})==66
    z=pd.DataFrame(rows)
    write(z,TAB/'dictionary.tsv')
    print('N matching',z.match.sum(), 'of',len(z))
    if not z.match.all():raise ValueError('index dictionary sequence mismatch')
