# investigations/masking/ac_staged.py
"""Resume one already trimmed H3K27ac library, allowing no new transfers."""
from remap_shared import *

if __name__=='__main__':
    assert len(sys.argv)==6 and sys.argv[1:5]==['H3K27ac_late','--threads',sys.argv[3],'--accessions']
    name=sys.argv[5]
    row=read(META).query('run_accession==@name')
    assert len(row)==1 and row.xml_title.item().startswith('H3K27ac_late_')
    src=ARCHIVE/(name+'_trim.json')
    info=json.loads(src.read_text())
    lab=json.loads((RECORD/src.name).read_text())
    for key in ['total_pairs','route','filtered_pairs','summary','filtering']:assert info[key]==lab[key]
    assert info['run']==name and row.spots.item()==info['total_pairs']<32000000
    if not (ARCHIVE/(name+'_complete.json')).exists():
        for part in info['hashes']:
            t=TEMP/name/part
            assert t.is_file() and t.parent==TEMP/name and t.resolve()==t
    # align.trim rechecks the hashes of every staged file before reuse.
    align.log('reuse',name,hash_file(src),hash_file(Path(remap.__file__)))
    remap.space=verify_space
    align.download=prohibited
    remap.main()
