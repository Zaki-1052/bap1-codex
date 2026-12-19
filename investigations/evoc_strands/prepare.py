# investigations/evoc_strands/prepare.py
"""Freeze the panel and expected merged counts before any genomic strand measurement."""
from common import *
import json,shlex,shutil
BASE=Path(__file__).resolve().parent
KIT=BASE/'extract'
OLD=R/'investigations/direction/external_check'
COUNTS=W/'retained/quant'
TABLES=R/'investigations/acquisition/results'
ITEMS=['num_mc','num_hmc','num_modc','num_c','num_total']
LOCATION={'P12':P/'bigwig/quant_CG','adult':P/'quant_CG_adult'}


def metadata(stage):
    doc=one(LOCATION[stage],'modality_metadata_*.json')
    source=json.loads(doc.read_text())
    cmd=shlex.split(source['command'])
    assert cmd[1:3]==['export','quant'] and '--disable-strand-merging' not in cmd
    filename=cmd[cmd.index('--zarr-path')+1]
    assert filename.endswith('GRCm38_primary_assembly.dedup.CG.zarrz')
    ids=read(TABLES/'libraries.tsv').query('stage==@stage').sample_id.tolist()
    assert set(ids)=={Path(k).name.split('.')[0] for k in source['output_files']}
    print(stage,'metadata',doc,hash_file(doc),source['modality_version'])
    return dict(stage=stage,file=filename,samples=ids)


def main():
    f=OLD/'sites.tsv.gz'
    assert hash_file(f)=='5a199362c3464529c188aecb2ce74235733636ba1bb9aca5a4d5aefb5b15a08c'
    t=read(f)
    assert list(t.chrom.unique())==AUTO and len(t)==211420
    grid=read(TABLES/'tiles.tsv').set_index('chrom')
    records=[]
    for stage in ['adult','P12']:
        info=metadata(stage)
        seen=[]
        for c,x in t.groupby('chrom',sort=False):
            loc=COUNTS/stage/(c+'.npz')
            assert hash_file(loc)==grid.at[c,stage.lower()]
            with np.load(C/(c+'.npz')) as data:pos=data['pos']
            j=pos.searchsorted(x.base.to_numpy()-1)
            np.testing.assert_array_equal(pos[j],x.base-1)
            with np.load(loc) as z:
                assert list(z['sample_id'])==info['samples']
                assert [a.lower() for a in z['fields']]==ITEMS
                y=z['raw'][j]
            assert (y[:,:,2]+y[:,:,3]>0).all() and (y[:,:,2]+y[:,:,3]<=y[:,:,4]).all()
            assert np.min(y)>=0 and np.max(y)<2**32
            seen.append(y)
        arr=np.concatenate(seen).astype('<u4')
        assert arr.shape==(len(t),8,5)
        info['expected']=[hashlib.sha256(arr[:,j,:].tobytes()).hexdigest() for j in range(8)]
        records.append(info)
        print(stage,arr.shape,arr.max(),arr.sum((0,1)),flush=True)
    shutil.copyfile(f,KIT/f.name)
    m=dict(panel=hash_file(f),targets=len(t),fields=ITEMS,datasets=records)
    (KIT/'spec.json').write_text(json.dumps(m,indent=2)+'\n')
    print('prepared',hash_file(KIT/'spec.json'))


if __name__=='__main__':main()
