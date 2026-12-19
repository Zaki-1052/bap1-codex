# investigations/polycomb/code/mask_compare.py
"""Map the same labeled pairs to the two independently checked mouse references."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from checkpoint_me3 import BIN, INDEX, cmdline, log, save
from helpers import AUTO, HERE, LENGTHS, TAB, W, hash_file, read, write
from mask_samples import CACHE, STORE, PANEL, ranges, validate_archive, trim

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
READER=STORE/'mask_pairs'
INDICES=TAB/'mask_h3k27_indices.tsv'
LABELS=('hard','full')
FIELDS=['unmapped','single','discordant','proper','auto','high','tlen_disagree']
SPOT=np.dtype([('spot','<u4'),('first','<u4'),('second','<u4'),('len1','<u2'),('len2','<u2'),
              ('ch','u1'),('mapq','u1'),('forward','u1'),('state','u1')])
assert SPOT.itemsize==20 and sys.byteorder=='little'


def reference_records(name, index):
    """Check the actual named contigs in addition to all six index files."""
    rows=[]
    cmd=cmdline([BIN/'bowtie2-inspect','-s',index])
    summary=subprocess.run(cmd,capture_output=True,check=True,text=True)
    contigs={k.split('\t')[1].split(' ')[0]:int(k.split('\t')[2])
             for k in summary.stdout.splitlines() if k.startswith('Sequence-')}
    assert len(contigs)==66 and all(contigs[c]==LENGTHS[c] for c in AUTO)
    for suffix in ('1','2','3','4','rev.1','rev.2'):
        path=index.parent/(index.name+'.'+suffix+'.bt2')
        rows.append(dict(reference=name,index_path=index,extension=suffix,path=path,bytes=path.stat().st_size,
                         mtime=path.stat().st_mtime_ns,sha256=hash_file(path)))
        print(rows[-1],flush=True)
    return contigs,rows


def prepare_indices():
    original=read(TAB/'conway_reference.tsv')
    source=original[original.organism.eq('mouse')].set_index('path')
    assert len(source)==6
    hard_seq,hard=reference_records('hard',INDEX)
    assert all(a['sha256']==source.at[str(a['path']),'sha256'] for a in hard)
    full_path=Path(os.environ['MM10_FULL_INDEX'])
    assert full_path!=INDEX
    full_seq,full=reference_records('full',full_path)
    assert hard_seq==full_seq
    assert all(a['sha256']!=b['sha256'] for a,b in zip(hard,full,strict=True))
    frame=pd.DataFrame(hard+full)
    write(frame,INDICES)


def verify_indices():
    frame=read(INDICES)
    assert len(frame)==12
    for f in frame.itertuples():
        path=Path(f.path)
        if path.stat().st_size!=f.bytes or path.stat().st_mtime_ns!=f.mtime:
            raise RuntimeError(('Index source changed, verify before proceeding',path))
    choices={k:Path(frame.loc[frame.reference.eq(k),'index_path'].drop_duplicates().item()) for k in LABELS}
    assert choices['hard']==INDEX and choices['full']!=INDEX
    return choices


def endpoints(x):
    """Joint endpoints for proper paired reads, independent of mate orientation."""
    left=np.minimum(x['first'],x['second'])
    end=np.maximum(x['first']+x['len1'],x['second']+x['len2'])
    assert (end>=left).all()
    return left,end


def inspect(values,n,stats):
    assert len(values)==sum(stats[k] for k in FIELDS[:4])==n
    assert (values['spot']>0).all() and np.unique(values['spot']).size==n
    assert np.array_equal(np.bincount(values['state'],minlength=4),[stats[k] for k in FIELDS[:4]])
    proper=values['state']==3
    assert np.array_equal(values['ch']>0,proper)
    assert int(values['ch'].max())<=23
    left,end=endpoints(values)
    assert np.array_equal(end-left>0,proper)
    autosome=proper & (values['ch']<=19)
    assert int(autosome.sum())==stats['auto']
    assert int((autosome & (values['mapq']>=30)).sum())==stats['high']
    bounds=np.asarray([0]+[LENGTHS[c] for c in AUTO])
    assert (end[autosome]<=bounds[values['ch'][autosome]]).all()


def align(paths, destination, label, reference, n, offset, threads):
    """Keep every spot, even if both mates fail or are discordant."""
    cmd=[BIN/'bowtie2','-p',threads,'--dovetail','--phred33','--seed','1',
         '-s',offset,'-u',n,'-x',reference,'-1',paths[0],'-2',paths[1]]
    process=subprocess.Popen(cmdline(cmd),stdout=subprocess.PIPE,cwd=destination.parent)
    try:
        reader=subprocess.run(cmdline([READER,'-',destination]),stdin=process.stdout,
                              stdout=subprocess.PIPE,cwd=destination.parent,text=True)
    finally:
        process.stdout.close()
        code=process.wait()
    log('mapper',code,'reader',reader.returncode)
    if code or reader.returncode:
        raise RuntimeError((label,code,reader.returncode))
    metrics=dict(zip(FIELDS,[int(t) for t in reader.stdout.split()],strict=True))
    assert destination.stat().st_size==n*SPOT.itemsize
    inspect(np.fromfile(destination,SPOT),n,metrics)
    proof=dict(label=label,offset=offset,n=n,threads=threads,path=destination.name,sha=hash_file(destination),
               reference=str(reference),reader=hash_file(READER),**metrics)
    save(destination.with_suffix('.json'),proof)
    log('verified',proof)


def parts(work, label, ref, info, portion, threads):
    total=info['after_pairs']
    offset=0
    results=[]
    while offset<total:
        dest=work/f'{label}_{offset}.bin'
        proof=dest.with_suffix('.json')
        if not proof.is_file():
            paths=[work/f'trimmed{j}.fq' for j in (1,2)]
            assert [hash_file(p) for p in paths]==info['trimmed']
            n=min(total-offset,threads*portion)
            align(paths,dest,label,ref,n,offset,threads)
            return None
        note=json.loads(proof.read_text())
        assert note['label']==label and note['offset']==offset and note['reference']==str(ref)
        assert note['reader']==hash_file(READER) and note['path']==dest.name
        assert 0<note['n']<=total-offset
        results.append(note)
        offset+=note['n']
    return results


def checked_sample(info, segments, work):
    output={'spot':None}
    qc={}
    for key,blocks in segments.items():
        arrays=[]
        for note in blocks:
            file=work/note['path']
            assert hash_file(file)==note['sha']
            arrays.append(np.fromfile(file,SPOT))
        x=np.concatenate(arrays)
        x=x[np.argsort(x['spot'])]
        metrics={k:sum(item[k] for item in blocks) for k in FIELDS}
        inspect(x,info['after_pairs'],metrics)
        qc.update({key+'_'+k:v for k,v in metrics.items()})
        if output['spot'] is None:
            source=np.asarray(info['ranges'])
            groups=np.searchsorted(source[:,2],x['spot'])
            assert (x['spot']>=source[groups,1]).all()
            assert np.all(np.diff(x['spot'].astype('i8'))>0)
            output['spot']=x['spot'].copy()
            output['stratum']=source[groups,0].astype('u1')
        else:
            np.testing.assert_array_equal(x['spot'],output['spot'])
        output.update({key+'_'+k:x[k].copy() for k in SPOT.names[1:]})
    return pd.DataFrame(output),qc


def merge(r,info,parts_by_label,folder):
    table,metrics=checked_sample(info,parts_by_label,folder)
    target=STORE/(r.run_accession+'.parquet')
    pq.write_table(pa.Table.from_pandas(table,preserve_index=False),target,
                   use_dictionary=['stratum']+[key+'_'+col for key in LABELS
                        for col in ['ch','mapq','forward','state','len1','len2']],compression='zstd')
    assert pq.ParquetFile(target).metadata.num_rows==info['after_pairs']
    meta=dict(run=r.run_accession,label=r.label,stage=r.stage,condition=r.condition,rep=r.rep,
              source_md5=r.md5,selected=info['n'],posttrim=info['after_pairs'],
              sha=hash_file(target),bytes=target.stat().st_size,indices=hash_file(INDICES),
              reader=hash_file(READER),**metrics)
    save(STORE/(r.run_accession+'_parts.json'),parts_by_label)
    save(STORE/(r.run_accession+'_complete.json'),meta)
    log('complete',meta)
    for p in parts_by_label.values():
        for chunk in p:
            (folder/chunk['path']).unlink()
    for m in [1,2]:
        (folder/f'trimmed{m}.fq').unlink()


def run(threads,portion,prep):
    assert 1<=threads<=4 and 100000<=portion<=1500000
    roster=read(PANEL)
    assert len(roster)==16 and roster.run_accession.is_unique
    proofs=[]
    for r in roster.itertuples(index=False):
        evidence=STORE/(r.run_accession+'_complete.json')
        if evidence.is_file():
            done=json.loads(evidence.read_text())
            assert done['indices']==hash_file(INDICES) and done['reader']==hash_file(READER)
            assert done['source_md5']==r.md5 and done['label']==r.label and done['run']==r.run_accession
            assert done['bytes']==(STORE/(r.run_accession+'.parquet')).stat().st_size
            proofs.append(done)
            continue
        folder=CACHE/r.run_accession
        folder.mkdir(exist_ok=True)
        log('next',r.run_accession,r.label,'threads',threads)
        if shutil.disk_usage(folder).free<57*1024**3:
            raise RuntimeError('protect disk during reference assessment')
        tr=STORE/(r.run_accession+'_trim.json')
        if not tr.exists():
            if not (folder/'source.json').exists():
                validate_archive(r,folder)
            else:
                trim(r,folder)
            return False
        info=json.loads(tr.read_text())
        assert info['source_md5']==r.md5 and info['ranges']==ranges(r)
        if prep:
            print('first paired read sample is ready for simultaneous mapping',flush=True)
            return True
        refs=verify_indices()
        groups={}
        for label in LABELS:
            assembled=parts(folder,label,refs[label],info,portion,threads)
            if assembled is None:
                return False
            groups[label]=assembled
        merge(r,info,groups,folder)
        return False
    assert len(proofs)==16
    for row in proofs:
        assert row['sha']==hash_file(STORE/(row['run']+'.parquet'))
    write(pd.DataFrame(proofs),TAB/'mask_h3k27_complete.tsv')
    return True


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--threads',type=int,default=1)
    parser.add_argument('--portion',type=int,default=600000)
    parser.add_argument('--prepare-first',action='store_true')
    parser.add_argument('--indices',action='store_true')
    options=parser.parse_args()
    if options.indices:
        prepare_indices()
    else:
        print('finished' if run(options.threads,options.portion,options.prepare_first) else 'more',flush=True)
