# investigations/masking/finish.py
"""Process late immutable chunks of one staged library while its first chunks align.

The ordinary collector validates every linked output. There are no new
trims or new reads. Each additional mapper writes only in its own scratch
tree, using the same input names, assigned index, seed and software.
"""
from remap import *
import remap,os


def run():
    opt=ArgumentParser()
    opt.add_argument('index',choices=['full','lab'])
    opt.add_argument('accession',choices=['SRR37101575','SRR37101566','SRR37101563'])
    opt.add_argument('first',type=int)
    opt.add_argument('threads',type=int)
    args=opt.parse_args()
    assert 4<=args.threads<=10
    if args.index=='full':remap.setup()
    assert align.RET.resolve() in [TARGET.resolve(),ORIGINAL.resolve()]
    assert (args.index=='lab')==(align.DATA==RECORD)
    path=align.DATA/(args.accession+'_trim.json')
    meta=json.loads(path.read_text())
    assert meta['run']==args.accession
    assert hash_file(path)==hash_file(RECORD/path.name)
    impl=json.loads((ARCHIVE/'implementation.json').read_text())
    assert hash_file(Path(align.__file__))==impl['engine']
    assert hash_file(align.RET/'pairs')==impl['binary'] and hash_file(align.BIN/'bowtie2-align-s')==impl['mapper']
    r,=[q for q in read(META).itertuples() if q.run_accession==args.accession]
    folder=align.TEMP/args.accession
    private=W/'scratch/masking/tail'/args.index/args.accession
    private.mkdir(exist_ok=True,parents=True)
    os.environ['TMPDIR']=str(private)
    assert private.resolve()==private and folder.resolve()==folder and folder!=private
    align.log('extra worker',args.index,args.accession,hash_file(path),align.INDEX,impl['engine'])
    for tag in reversed(meta['pairs']):
        if int(tag)<args.first:continue
        ready=align.DATA/(args.accession+'_complete.json')
        if ready.is_file():break
        done=folder/(tag+'.json')
        if done.exists():continue
        missing=[u for u in meta['pairs'] if u<tag and not (folder/(u+'.json')).exists()]
        if len(missing)<3:
            align.log('remaining for original collector',tag,len(missing));break
        if shutil.disk_usage(W).free/1024**3<48:raise RuntimeError('Check workspace reserve')
        group=[]
        for i in [1,2]:
            name=tag+'.trim'+str(i)+'.fq.gz'
            target=private/name
            other=folder/name
            assert other.resolve()==other
            if not target.exists():os.link(other,target,follow_symlinks=False)
            assert target.samefile(other)
            assert hash_file(target)==meta['hashes'][name]
            group.append(target)
        z=align.align_chunk(r,tag,private,args.threads)
        packed=private/(tag+'.bin')
        record=private/(tag+'.json')
        assert hash_file(packed)==z['sha256'] and json.loads(record.read_text())==z
        out=folder/packed.name
        gap=[u for u in meta['pairs'] if u<tag and not (folder/(u+'.json')).exists()]
        # Never overwrite an active result, and leave a safety margin to the head.
        if len(gap)<2 or out.exists() or done.exists() or ready.exists():
            align.log('not used by primary after catch-up',tag,len(gap));break
        os.link(packed,out,follow_symlinks=False)
        os.link(record,done,follow_symlinks=False)
        align.log('verified immutable chunk',tag,z['sha256'])
        for f in group+[packed,record]:f.unlink()
    align.log('extra worker complete',args.index,args.accession)


if __name__=='__main__':run()
