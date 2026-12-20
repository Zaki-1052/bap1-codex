# investigations/discordance/code/within_control.py
"""Match CGs in different bands of the same site on control chemistry measured in other libraries."""
import numpy as np
import pandas as pd
import sys,subprocess
from concurrent.futures import ThreadPoolExecutor
from scipy.special import logit
from measure import bases
from regions import TAB,BIG,boundaries,AUTO,read,write
from estimate import read_designs,score_matrix

DEST=BIG/'chemistry_pairs'
ZONE=['core','mid','outer']
SPECS=['all','adult','both','typed']

def pull(x,p,zone):
    idx=p.searchsorted(boundaries(x,zone))
    left,right=idx[:,[0,2]].ravel(),idx[:,[1,3]].ravel()
    n=right-left
    jj=np.arange(n.sum())+np.repeat(left-np.r_[0,n.cumsum()[:-1]],n)
    row=np.repeat(np.repeat(np.arange(len(x)),2),n)
    assert np.array_equal(np.bincount(row,minlength=len(x)),n.reshape(-1,2).sum(1))
    return row,jj

def match(n,r0,i0,r1,i1,stratum,m):
    # Equal mass on the two sides of every occupied stratum in an individual locus.
    idx0=r0*100000+stratum[i0]
    idx1=r1*100000+stratum[i1]
    a=np.unique(idx0,return_counts=True)
    b=np.unique(idx1,return_counts=True)
    codes,u,v=np.intersect1d(a[0],b[0],assume_unique=True,return_indices=True)
    mass=np.zeros(n)
    data=[]
    for idx,loc,k,tab in [(idx0,i0,u,a),(idx1,i1,v,b)]:
        use=np.isin(idx,codes)
        weights=np.minimum(a[1][u],b[1][v])/tab[1][k]
        w=weights[np.searchsorted(codes,idx[use])]
        pos=idx[use]//100000
        z=np.bincount(pos,w,minlength=n)
        if len(data)==0:mass=z
        else:np.testing.assert_allclose(mass,z)
        mat=np.zeros((n,m.shape[1]))
        for col in range(m.shape[1]):
            value=np.bincount(pos,w*m[loc[use],col],minlength=n)
            mat[:,col]=np.divide(value,mass,where=mass>0,out=np.zeros_like(mass))
        data.append(mat)
    return mass,data

def extract(c):
    reg=pd.read_parquet(TAB/'panel.parquet',filters=[('chrom','=',c)])
    _,p,obs,den=bases(c)
    t=100.*obs[:,:,2]/den
    h=100.*obs[:,:,1]/den
    regions={z:pull(reg,p,z) for z in ZONE}
    records=[]
    for j in [0,1]:
        cal=[8+j,10+j]
        tests=[9-j,11-j]
        base=t[:,cal].mean(1)
        bins=(base//5).clip(max=19).astype(int)
        young=(t[:,[j,2+j]].mean(1)//10).clip(max=9).astype(int)
        hbins=(h[:,cal].mean(1)//5).clip(max=19).astype(int)
        strata={'all':np.zeros(len(p),dtype=int),'adult':bins,'both':bins*10+young,'typed':bins*20+hbins}
        values={}
        for k,col in enumerate(tests):
            values[f'T{k}']=t[:,col+4]-t[:,col]
            values[f'H{k}']=h[:,col+4]-h[:,col]
            values[f'C{k}']=t[:,col]
            values[f'CH{k}']=h[:,col]
        mm=np.column_stack(list(values.values()))
        for z1,z2 in [('core','mid'),('core','outer'),('mid','outer')]:
            for sel,labels in strata.items():
                mass,(a,b)=match(len(reg),*regions[z1],*regions[z2],labels,mm)
                out={'row':reg.row,'fold':j,'pair':z1+'_'+z2,'strata':sel,'mass':mass.astype('i4')}
                assert np.allclose(out['mass'],mass) or np.allclose(np.round(mass),mass)
                out['mass']=np.rint(mass).astype('i4')
                for ix,key in enumerate(values):
                    out[key+'x']=a[:,ix]
                    out[key+'y']=b[:,ix]
                records.append(pd.DataFrame(out))
    d=pd.concat(records,ignore_index=True)
    d.to_parquet(DEST/(c+'.parquet'),compression='zstd',index=False)
    print(c,len(d))

def run(c):
    subprocess.run([sys.executable,'-u',__file__,c],check=True)
if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    if len(sys.argv)==1:
        with ThreadPoolExecutor(4) as pool:list(pool.map(run,AUTO))
        t=pd.concat([pd.read_parquet(DEST/(c+'.parquet')) for c in AUTO],ignore_index=True)
        t.to_parquet(TAB/'cg_pairs.parquet',compression='zstd',index=False)
    else:extract(sys.argv[1])
