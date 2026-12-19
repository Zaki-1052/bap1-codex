# reviews/mixture_critique/strand_offsets.py
"""Compare both published marks near isolated autosomal CpG dyads, independent of coverage."""
import hashlib
import os
from pathlib import Path
from contextlib import ExitStack

import numpy as np
import pandas as pd
import pyBigWig as bw

from measurements import read,save,check,ACQ,OUT,RAW,PRIOR
from map_tracks import KEEP

DELTAS=np.arange(-2,4)
REF=Path(os.environ['WORK'])/'retained/atlas/dyads/coordinates.npz'
NAMES=['P7_h','P7_m','P21_h','P21_m']


def get_values(db,c,length,pos):
    result=np.full((len(pos),4,len(DELTAS)),np.nan,dtype='f4')
    step=8_000_000
    for left in range(0,length,step):
        right=min(left+step,length)
        i,j=pos.searchsorted([left,right])
        if i==j:continue
        start=max(0,left-2)
        end=min(length,right+3)
        index=pos[i:j,None]-start+DELTAS[None,:]
        assert index.min()>=0 and index.max()<end-start
        for k,handle in enumerate(db):
            z=handle.values(c,start,end,numpy=True)
            result[i:j,k]=z[index]
    return result


def summarize(z,mode,chrom,by_offset,by_pair,overlap):
    tag=dict(group=mode,chrom=chrom,n=len(z))
    for k,label in enumerate(NAMES):
        for j,offset in enumerate(DELTAS):
            x=z[:,k,j]
            finite=np.isfinite(x)
            by_offset.append(dict(**tag,track=label,offset=offset,covered=finite.sum(),
                           positive=(x>0).sum(),zero=(x==0).sum(),total=np.nansum(x,dtype='f8')))
    for age,k in [('P7',0),('P21',2)]:
        h=z[:,k];m=z[:,k+1]
        for a in [0,1,2]:
            x=h[:,a+2]
            have_h=np.isfinite(x)
            for b in [0,1,2]:
                y=m[:,b+2]
                have_m=np.isfinite(y)
                total=x.astype(float)+y
                both=have_h&have_m
                by_pair.append(dict(**tag,age=age,h_offset=a,m_offset=b,
                            n_h=have_h.sum(),n_m=have_m.sum(),n_both=both.sum(),h_only=(have_h&~have_m).sum(),
                            h_positive_pair=((x>0)&both).sum(),both_positive=((x>0)&(y>0)).sum(),
                            excess=(total>100.0001).sum(),exact100=(np.abs(total-100)<.0001).sum(),
                            sum_pair=np.nansum(total)))
        for shift in [0,1]:
            for side in [0,1]:
                have=np.isfinite(h[:,2+shift+side])
                same=np.isfinite(m[:,2+shift+side]);opp=np.isfinite(m[:,2+shift+1-side])
                n=np.bincount(same[have].astype(int)+2*opp[have].astype(int),minlength=4)
                assert n.sum()==have.sum()
                overlap.append(dict(**tag,age=age,shift=shift,h_position=side+shift,n_h=have.sum(),
                               m_neither=n[0],m_same_only=n[1],m_opposite_only=n[2],m_both=n[3]))


def main():
    print('pyBigWig',bw.__version__)
    print('full reference key',REF,hashlib.sha256(REF.read_bytes()).hexdigest())
    with np.load(REF) as z:key=z['all_cg']
    assert np.all(np.diff(key)>0) and len(key)==20383623
    offsets=[];pairs=[];overlap=[]
    table=read(OUT/'laas_tracks.tsv')
    length=read(ACQ/'tiles.tsv').set_index('chrom').basepairs
    assert table['sample'].tolist()==[f'GSM{9705183+j}' for j in range(4)]
    with ExitStack() as resources:
        db=[]
        for row in table.itertuples():
            check(KEEP/row.track,row.sha256)
            db.append(resources.enter_context(bw.open(str(KEEP/row.track))))
        for n in range(1,20):
            chrom=f'chr{n}'
            size=int(length[chrom])
            assert all(track.chroms(chrom)==size for track in db)
            i,j=key.searchsorted([n*(1<<28),(n+1)*(1<<28)])
            pos=key[i:j]-n*(1<<28)
            distances=np.diff(np.r_[-100,pos,size+100])
            assert np.all(distances>=2)
            isolated=(distances[:-1]>4)&(distances[1:]>4)&(pos>=2)&(pos+3<size)
            with np.load(RAW/'selected'/f'{chrom}.npz') as f:
                label=np.isin(pos[isolated],f['pos'])
            data=get_values(db,chrom,size,pos[isolated])
            for name,sub in [('genome',data),('direction',data[label])]:
                summarize(sub,name,chrom,offsets,pairs,overlap)
            print(chrom,isolated.sum(),label.sum(),flush=True)
    for file,items,group in [('offset',offsets,['track','offset']),('pair',pairs,['age','h_offset','m_offset']),
                             ('overlap',overlap,['age','shift','h_position'])]:
        by=save(items,f'geo_{file}_chrom.tsv')
        total=by.groupby(['group',*group]).sum(numeric_only=True).reset_index()
        save(total,f'geo_{file}.tsv')
        print(total[total.group=='genome'].to_string(index=False))


if __name__=='__main__':main()
