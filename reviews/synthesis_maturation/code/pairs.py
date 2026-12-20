# reviews/synthesis_maturation/code/pairs.py
"""Test simple dilution or enrichment by each measured mature class, each on its own paired support."""
from model import *
from cg import num_calls
from compare import laboratory, BOOT, summary
from conditional import resample
import h5py
def paired_cg():
    p,w=definitions()
    p=p.loc[p.index.isin(w[w.comparison=='raw_U'].row)]
    libs,_=samples()
    atlas=W/'atlas/dyads'
    r=read(A/'tiles.tsv').set_index('chrom')
    checked=read(OUT/'mature_input.tsv').set_index(['category','half'])
    for key,m in checked.iterrows():check(atlas/f'{key[0]}_{key[1]}.h5',m.sha256)
    with np.load(atlas/'coordinates.npz') as h:
        keys=h['all_cg'][h['keep']]
    records=[]
    for i,c in enumerate(CHROM,1):
        y=p[p.chrom==c]
        a,b=keys.searchsorted(np.array([i,i+1])*SHIFT)
        pos=keys[a:b]-i*SHIFT
        keep=mask_points(pos,y.center.to_numpy())
        check(W/f'cg/{c}.npz',r.at[c,'grid'])
        with np.load(W/f'cg/{c}.npz') as h:
            mask=np.all(h['rates']>=0,axis=(1,2))
            np.testing.assert_array_equal(h['pos'][mask],pos)
        obs=[]
        valid=keep.copy()
        for stage in ['P12','adult']:
            u,q=num_calls(libs,stage,c,r.at[c,stage.lower()],mask,keep)
            valid&=q
            obs.append(u)
        lab=np.hstack(obs)
        for name in SOURCES:
            t=np.zeros((len(lab),2),dtype='i4')
            for j in [0,1]:
                with h5py.File(atlas/f'{name}_{j}.h5') as h:
                    t+=h['reads'][a:b][keep]
            f=point_rates(t)
            if name=='Granule':
                granule=f
                continue
            values=np.column_stack([lab,granule,f])
            use=valid[keep]&np.isfinite(values).all(axis=1)
            records.append(profile(pos[keep],values,y,use,name,[f'T{j}' for j in range(16)]+['ref','other']))
        print('completed',c)
    return pd.concat(records,ignore_index=True)

def paired_cac():
    p,w=definitions()
    p=p.loc[p.index.isin(w[w.comparison=='raw_U'].row)]
    with np.load(KEEP/'selected_cac.npz') as f:
        keys=f['keys']
        b=f['measured']
        a=f['counts']
        assert f['sources'].tolist()==SOURCES
    records=[]
    for i,c in enumerate(CHROM,1):
        y=p[p.chrom==c]
        start,end=keys.searchsorted(np.array([i,i+1])*SHIFT)
        pos=keys[start:end]-i*SHIFT
        sel=mask_points(pos,y.center.to_numpy())
        t=point_rates(a[start:end][sel])
        for j,s in enumerate(SOURCES):
            if j==0:continue
            v=np.column_stack([b[start:end][sel],t[:,0],t[:,j]])
            use=np.isfinite(v).all(axis=1)
            records.append(profile(pos[sel],v,y,use,s,['ctrl','mut','ref','other']))
    return pd.concat(records,ignore_index=True)

def compare(df,code):
    p,w=definitions()
    w=w[w.comparison=='raw_U']
    ids=laboratory(code)
    traces=['d_core','d_mid','d_outer','d_core_outer','d_core_mid']
    rows=[]; data=[]; by=[]
    for name,a in df.groupby('coverage'):
        eligible=a[a[[z+'_n' for z in BANDS]].min(1)>0].set_index('row')
        screens=[]
        for assignment,t in w[w.row.isin(eligible.index)].groupby('assignment'):
            done=[]
            for arm in ['KR','Ac']:
                s=t[t.group==arm]
                vals=eligible.loc[s.row]
                z=[]
                for band in BANDS:
                    cols=ids[assignment]
                    lab=vals[band+'_'+cols['adult_M']]-vals[band+'_'+cols['adult_C']]
                    ref=vals[band+'_other']-vals[band+'_ref']
                    z+= [lab,ref]
                mean,src=resample(np.column_stack(z),s.w.to_numpy(),p.loc[s.row,'chr_n'].to_numpy())
                done.append(mean.reshape(len(mean),3,2))
                meta=dict(code=code,source=name,assignment=assignment,arm=arm)
                rows.append(dict(**meta,n=len(s),mass=s.w.sum(),ess=s.w.sum()**2/(s.w**2).sum()))
                for j,chrom in enumerate(src,1):
                    by.append(dict(**meta,chrom=j,w=chrom[0],**dict(zip([k+'_'+l for k in BANDS for l in ['lab','ref']],chrom[1:]))))
            assert len(done)==2
            diff=done[1]-done[0]
            screens.append(np.concatenate([diff,diff[:,0:1,:]-diff[:,[2,1],:]],axis=1))
        assert len(screens)==8
        y=np.stack(screens)
        measured=y[...,0].mean(axis=0)
        ref=y[...,1].mean(axis=0)
        allowed=np.abs(y[...,1]).mean(axis=0)
        for label,d in [('measured',measured),('full_shift',ref),('range',allowed),('excess',np.abs(measured)-allowed)]:
            for j,col in enumerate(traces):
                data.append(dict(code=code,source=name,metric=label,contrast=col,**summary(d[:,j])))
    write(rows,f'{code}_pairs_support.tsv')
    write(by,f'{code}_pairs_sums.tsv.gz')
    z=write(data,f'{code}_pairs.tsv')
    print(z.query("contrast=='d_core_outer'").pivot(index='source',columns='metric',values=['mean','lo','hi']).round(2).to_string())
if __name__=='__main__':
    compare(paired_cg(),'cg')
    compare(paired_cac(),'cac')
