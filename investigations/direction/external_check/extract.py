#!/usr/bin/env python3
# investigations/direction/external_check/extract.py
"""Read a fixed CpG panel from the eight existing adult EM-seq methylKit files.

Python 3.8+, standard library only. Inputs are opened read-only. The program
has no network, shell, scheduler or package dependency. It writes one new
ZIP file and refuses to overwrite a result. See README.md.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import sys
import time
from zipfile import ZipFile, ZIP_DEFLATED

HOME=Path(__file__).resolve().parent
RECORD=struct.Struct('<IH')
HEADER=[b'chrBase',b'chr',b'base',b'strand',b'coverage',b'freqC',b'freqT']
VALID={('chr'+str(k)).encode() for k in range(1,20)}
PLASMID=b'plasmid_puc19c'
ORIGINAL=Path('/expanse/lustre/projects/csd940/zalibhai/emseq/em-seq_output/methylDackelExtracts')


def require(value,reason):
    if not value:
        raise ValueError(reason)


def sha(path):
    code=hashlib.sha256()
    with path.open('rb') as stream:
        for piece in iter(lambda:stream.read(1024*1024),b''):
            code.update(piece)
    return code.hexdigest()


def template():
    details=json.loads((HOME/'panel.json').read_text())
    path=HOME/'sites.tsv.gz'
    require(details['assembly']=='mm10' and sha(path)==details['sha256'],'Unexpected target panel')
    index={}
    with gzip.open(path,'rb') as handle:
        require(handle.readline().split()==[b'chrom',b'base'],'Unexpected panel columns')
        for j,line in enumerate(handle):
            ch,first=line.split()
            require(ch in VALID and int(first)>0,'Unexpected chromosome or coordinate')
            for chrom in (ch,ch[3:]):
                for strand in range(2):
                    key=chrom+b'.'+str(int(first)+strand).encode()
                    index[key]=2*j+strand
    require(len(index)==4*details['sites'],'Repeated or missing target coordinates')
    return details,index


def locate(folder,details):
    require(folder.is_dir(),'Pass the methylDackelExtracts directory with --source.')
    files=[p for p in folder.iterdir() if p.is_file() and
           p.name.lower().endswith(('_cpg.methylkit.gz','_cpg.methylkit'))]
    sources=[]
    for row in details['libraries']:
        hit=[p for p in files if p.name.startswith(row['prefix']+'_')]
        require(len(hit)==1,'Expected one CpG methylKit file for '+row['prefix']+', found '+str(len(hit)))
        sources.append((row,hit[0]))
    require(len(set(p for _,p in sources))==8,'Expected eight distinct files')
    return sources


def parse_rate(r):
    # Each stored count is the submitted read depth and the reported C
    # percentage in hundredths of a percentage point. Preserve rounding.
    n=int(r[-3])
    c=float(r[-2])
    t=float(r[-1])
    require(0<n<=4294967295 and 0.<=c<=100. and 0.<=t<=100. and abs(c+t-100.)<.011,'Invalid rate or depth')
    cm=round(c*100)
    require(abs(c*100-cm)<1.e-6,'More than two decimal places in the CpG percentage')
    return n,cm


def collect(item,path,index,size):
    tick=time.monotonic()
    op=gzip.open if path.suffix.lower()=='.gz' else open
    out=bytearray(2*size*RECORD.size)
    seen=bytearray(2*size)
    pos=[]
    nrow=0
    start=path.stat()
    print('Reading',item['sample'],path.name,flush=True)
    with op(path,'rb') as data:
        require(data.readline().split()==HEADER,'Unexpected methylKit header in '+path.name)
        for nrow,line in enumerate(data,1):
            key,tab,tail=line.partition(b'\t')
            loc=index.get(key)
            control=key.startswith(PLASMID+b'.')
            if loc is None and not control and nrow>1000 and nrow%1000000!=0:
                continue
            r=tail.split()
            require(tab and len(r)==6 and key==r[0]+b'.'+r[1],'Unexpected row format at '+str(nrow))
            require(r[2] in (b'F',b'R'),'Unexpected strand at '+str(nrow))
            if control:
                n,c=parse_rate(r)
                pos.append((int(r[1]),r[2].decode(),n,c))
            elif loc is not None:
                require((loc%2)==(r[2]==b'R'),'Wrong strand on a target at '+str(nrow))
                require(not seen[loc],'Duplicate target at '+str(nrow))
                n,c=parse_rate(r)
                RECORD.pack_into(out,RECORD.size*loc,n,c)
                seen[loc]=1
    end=path.stat()
    require(start.st_size==end.st_size and start.st_mtime_ns==end.st_mtime_ns,'Source changed during the run')
    forward=sum(seen[::2]);reverse=sum(seen[1::2])
    paired=sum(a and b for a,b in zip(seen[::2],seen[1::2]))
    require(0<paired<=min(forward,reverse)<=size,'No paired coverage on this panel')
    fingerprint=hashlib.sha256(json.dumps(sorted(pos),separators=(',',':')).encode()).hexdigest()
    verified=fingerprint==item['plasmid']
    meta=dict(sample=item['sample'],file=path.name,source_bytes=start.st_size,source_mtime_ns=start.st_mtime_ns,
              rows=nrow,panel_forward=forward,panel_reverse=reverse,panel_paired=paired,
              control_rows=len(pos),control_hash=fingerprint,control_matches=verified,records_sha256=hashlib.sha256(out).hexdigest())
    print(item['sample'],paired,'paired CpGs, control match',verified,'seconds',round(time.monotonic()-tick,1),flush=True)
    if not verified:
        print('Check source identity before analysis. Plasmid counts differ from the earlier export.',file=sys.stderr)
    return meta,out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=ORIGINAL,help='Directory of the eight CpG methylKit files')
    p.add_argument('--out',type=Path,default=Path('cg_strands.zip'),help='A new ZIP in a writable directory')
    p.add_argument('--list',action='store_true',help='Only verify the target and list matched input files')
    args=p.parse_args()
    details,index=template()
    files=locate(args.source,details)
    if args.list:
        for r,f in files:print(r['sample'],f.name,f.stat().st_size)
        return
    path=args.out
    tmp=path.with_name(path.name+'.part')
    require(not path.exists() and not tmp.exists(),'Choose a new output path. A result or partial file already exists.')
    log=dict(panel_sha256=details['sha256'],targets=details['sites'],script_sha256=sha(Path(__file__)),
             format='mm10_forward_C_1based_F_then_R_uint32_n_uint16_freqC_x100_le',libraries=[])
    with ZipFile(tmp,'x',compression=ZIP_DEFLATED,compresslevel=5) as z:
        for item,f in files:
            meta,out=collect(item,f,index,details['sites'])
            z.writestr(item['sample']+'.bin',out)
            log['libraries'].append(meta)
        z.writestr('manifest.json',json.dumps(log,indent=2)+'\n')
    with ZipFile(tmp) as z:
        require(z.testzip() is None and len(z.namelist())==9,'ZIP check failed')
    # An exclusive hard link prevents replacing an output even if another
    # run finished at this location during extraction. Both names share a directory.
    import os
    os.link(tmp,path)
    tmp.unlink()
    print('Saved',path.name,path.stat().st_size,'bytes',sha(path),flush=True)
    if not all(r['control_matches'] for r in log['libraries']):
        raise ValueError('The archive was saved, but the control mismatch requires review.')


if __name__=='__main__':main()
