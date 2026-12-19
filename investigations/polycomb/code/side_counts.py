# investigations/polycomb/code/side_counts.py
"""Count proper paired fragment midpoints on the two sides of each complete summit."""
import fragment_quant as fq
from side_response import *
from datetime import datetime,timezone
import json

MODE=['map30','unique','mono','short','long']
def one(x,r):
    print(datetime.now(timezone.utc).isoformat(),r.key,flush=True)
    assert hash_file(r.path)==r.sha256
    table=pd.read_parquet(r.path,use_threads=False)
    assert len(table)==r.expected and table.ch.is_monotonic_increasing
    source=table.groupby('ch').indices
    fields={(name,k,side):np.zeros(len(x),dtype='i4') for name in MODE for k in REGIONS for side in ['left','right']}
    depth={k:0 for k in MODE}
    checks=0
    for chrom,j in x.groupby('chrom').indices.items():
        p=x.center.to_numpy(dtype='i8')[j]//1000
        reads=table.iloc[source[int(chrom[3:])]]
        keep=reads.mapq.ge(30).to_numpy()
        span=reads.span.to_numpy(dtype='i8')
        mid=reads.left.to_numpy(dtype='i8')+(span-1)//2
        unique=keep&fq.mark_unique(reads)
        masks={'map30':keep,'unique':unique,'mono':keep&(span>=120)&(span<=220),'short':keep&(span<120),'long':keep&(span>220)}
        for key,mask in masks.items():
            pos=mid[mask]
            depth[key]+=len(pos)
            grid1=np.bincount(pos//1000,minlength=(LENGTHS[chrom]+999)//1000)
            cumul=np.r_[0,np.cumsum(grid1)]
            for region in REGIONS:
                for side in ('left','right'):
                    a,b=grid.positions(region,side)
                    lo=p+a;hi=p+b
                    val=cumul[hi]-cumul[lo]
                    assert val.min()>=0
                    # Directly check one offset per chromosome per range and side.
                    row=len(j)//2
                    z=int(np.sum((pos>=lo[row]*1000)&(pos<hi[row]*1000)))
                    assert z==val[row]
                    checks+=1
                    fields[key,region,side][j]=val
    profile=json.loads((fq.DEST/(r.key+'.json')).read_text())
    assert profile['source']==r.sha256
    assert all(depth[m]==profile[m] for m in MODE)
    for area in REGIONS:
        for side in ('left','right'):
            np.testing.assert_array_equal(fields['map30',area,side],sum(fields[k,area,side] for k in ['mono','short','long']))
    return fields,depth,checks

def run(age):
    x=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center','held']]
    assert x.landmark.is_unique and len(x)==4437
    q=fq.inputs(age).sort_values(['condition','rep']).reset_index(drop=True)
    assert q.rep.to_list()==list(range(1,5))*2
    assert q.condition.to_list()==['ctrl']*4+['mut']*4
    out={};info=[]
    for r in q.itertuples():
        vals,n,k=one(x,r)
        info.append(dict(key=r.key,condition=r.condition,rep=r.rep,checks=k,source=r.sha256,**n))
        for (kind,region,side),obs in vals.items():
            out[f'{kind}_{region}_{side}_{r.key}']=obs
    write(pd.DataFrame(info),TAB/f'side_{age}_depth.tsv')
    write(pd.concat([x,pd.DataFrame(out)],axis=1),TAB/f'side_{age}_counts.tsv.gz')
    print(pd.DataFrame(info).drop(columns='source').to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('age',choices=['early','adult'])
    run(p.parse_args().age)
