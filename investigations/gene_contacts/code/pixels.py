# investigations/gene_contacts/code/pixels.py
"""Compare observed contacts to chromosome- and separation-matched expectations."""
from inputs import AUTOS,SAMPLES,MAPS,TEMP,TARGET,COOL,MIN,MAX,TRACK,note,save,RNG
import numpy as np
import pandas as pd
import h5py

DEF=['center','same','other']


def scores(x,r,indices,chrom,s):
    valid=x.valid.to_numpy()
    assert valid[indices].all()
    center=indices[:,0]
    side=indices[:,1:]
    off=np.abs(center[:,None]-side)
    assert off.min()>=MIN and off.max()<=MAX
    assert np.issubdtype(r.dtype,np.integer)
    w=x[s].to_numpy()
    assert np.isfinite(w[valid]).all() and w[valid].min()>0
    # Use all eligible cis pairs, including zeros, for the reference means.
    ev=np.full((MAX+3,2),np.nan)
    notes=[]
    for j in range(MIN-2,MAX+3):
        take=valid[:-j]&valid[j:]
        b=r[:-j,j][take].astype(float)
        z=b*w[:-j][take]*w[j:][take]
        ev[j,:]=[z.mean(),b.mean()]
        notes.append([chrom,s,j,int(take.sum()),int(b.sum()),*ev[j]])
    assert ev[MIN-2:,:].min()>0
    assert valid[indices-1].all() and valid[indices+1].all()
    val=np.zeros((len(indices),2,2))
    for dc in [-1,0,1]:
        for ds in [-1,0,1]:
            a=center[:,None]+dc
            b=side+ds
            d=np.abs(a-b)
            obs=r[np.minimum(a,b),d]
            v=np.stack([obs*w[a]*w[b],obs],axis=2)/ev[d]
            val+=v/9
            if ds==0 and dc==0:
                single=v.copy()
    out={}
    for kind,m in [('area',val),('one',single)]:
        assert np.isfinite(m).all() and m.min()>=0
        for j,unit in enumerate(['ice','raw']):
            for k,tag in enumerate(['same','other']):
                out['_'.join([s,unit,kind,tag])]=m[:,k,j]
    return pd.DataFrame(out),notes


def direct(s,chrom,ix,stats,raw,x):
    # Direct access to the archived HDF5 triangles for two whole 3 x 3 examples.
    age,code=s.split('_',1)
    p=COOL/('adult_reps/'+code+'.5000.raw.cool' if age=='adult' else 'P13/reps/'+code+'_merged.5000.cool')
    rec=[]
    with h5py.File(p,'r') as h:
        ci=h['chroms/name'].asstr()[:].tolist().index(chrom)
        offset=h['indexes/chrom_offset'][ci]
        idx=h['indexes/bin1_offset']
        counts=h['pixels/count']
        refs=h['pixels/bin2_id']
        denom={j:np.array([a,b]) for _,_,j,n,v,a,b in stats[1]}
        for i in RNG.choice(len(ix),size=2,replace=False):
            a,left,right=ix[i]
            for target,b in zip(['same','other'],[left,right],strict=True):
                values=[]
                for u in [a-1,a,a+1]:
                    for v in [b-1,b,b+1]:
                        small,big=sorted([u,v])
                        mi,ma=idx[offset+small:offset+small+2]
                        ids=refs[mi:ma]
                        pick=np.flatnonzero(ids==big+offset)
                        obs=0 if not len(pick) else counts[mi+pick[0]]
                        assert obs==raw[small,big-small]
                        values.append(np.array([obs*x.at[small,s]*x.at[big,s],obs])/denom[big-small])
                ice,unscaled=np.mean(values,axis=0)
                for what,z in zip(['ice','raw'],[ice,unscaled],strict=True):
                    prev=stats[0].at[i,'_'.join([s,what,'area',target])]
                    np.testing.assert_allclose(z,prev,atol=1e-12,rtol=1e-12)
                rec.append([chrom,s,a,b,target,ice,unscaled])
    return rec


def run():
    parts=[]; reduced=[]; ex=[]; verify=[]
    for chrom in AUTOS:
        x=pd.read_parquet(TEMP/(chrom+'_weights.parquet'))
        t=pd.read_parquet(TEMP/(chrom+'_triples.parquet'))
        p=pd.read_parquet(TEMP/(chrom+'_peak.parquet'))
        ind=np.vstack([t[DEF],p[DEF]])
        assert np.array_equal(x.index,np.arange(len(x)))
        allscores=[]
        for s in SAMPLES:
            raw=np.load(note(MAPS/f'{s}_{chrom}.npy'),mmap_mode='r')
            assert raw.shape==(len(x),417)
            info=scores(x,raw,ind,chrom,s)
            verify.extend(direct(s,chrom,ind,info,raw,x))
            allscores.append(info[0])
            ex.extend(info[1])
        q=pd.concat(allscores,axis=1)
        splits=pd.concat([p[['peak']],q.iloc[len(t):].reset_index(drop=True)],axis=1)
        # Every pair receives equal weight inside one peak.
        compressed=splits.groupby('peak',sort=False).mean()
        reduced.append(compressed.reset_index())
        tab=pd.concat([t,q.iloc[:len(t)].astype('f4')],axis=1)
        tab['chrom']=chrom
        parts.append(tab)
        print('verified',chrom,len(t),len(compressed),flush=True)
    alltriples=pd.concat(parts,ignore_index=True)
    assert not alltriples.duplicated(['chrom','center','same','other']).any()
    frag=pd.read_parquet(TARGET/'peaks.parquet')
    out=frag.merge(pd.concat(reduced),on='peak',validate='one_to_one',how='inner')
    assert len(out)==len(frag)
    save(out,'peak_contacts.parquet')
    save(alltriples,'triples.parquet')
    save(pd.DataFrame(ex,columns=['chrom','sample','lag5','pairs','sum','ice_avg','raw_avg']),'reference.tsv.gz')
    save(pd.DataFrame(verify,columns=['chrom','sample','center','bin','arm','ice','raw']),'direct.tsv')
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'sources_maps.tsv')
    print('Grid',len(alltriples),'peak assignments',len(out),'source checks',len(verify)*9)


if __name__=='__main__':
    run()
