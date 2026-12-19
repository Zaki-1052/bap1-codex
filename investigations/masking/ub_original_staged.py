# investigations/masking/ub_original_staged.py
"""Resume previously trimmed original mates without another transfer on the lab index."""
from remap_shared import prohibited,verify_space
from remap import align,RECORD,META,W,hash_file,json,sys,read

if __name__=='__main__':
    assert sys.argv[1:]==['--threads','6','--marks','H2AK119ub','--accessions','SRR37101563']
    name=sys.argv[-1]
    row=read(META).query('run_accession==@name')
    assert len(row)==1 and row.xml_title.item().startswith('H2AK119ub_late_')
    src=RECORD/(name+'_trim.json')
    t=json.loads(src.read_text())
    assert t['run']==name and row.spots.item()==t['total_pairs']<27000000 and t['route']=='original'
    assert align.TEMP==W/'scratch/fragments' and align.DATA==RECORD
    align.log('staged',name,hash_file(src),align.INDEX)
    align.free=verify_space
    align.download=prohibited
    align.main()
