# investigations/polycomb/code/pif_maps.py
"""Measure age-specific contact strength and local controls at independent promoter links."""
from pif_frames import *
import argparse
DIRECT=MAP/'promoter_contacts'

def extract(mat,w,base,a,b):
    v=np.zeros_like(a,dtype=float)
    total=np.zeros_like(a,dtype='int64')
    central=np.zeros_like(v)
    for i in [-1,0,1]:
        for j in [-1,0,1]:
            left=np.minimum(a+i,b+j)
            dist=np.abs((a+i)-(b+j))
            x=mat[left,dist]
            raw=x*w[a+i]*w[b+j]/base[dist]
            total+=x
            v+=raw/9
            if i==0 and j==0:central=raw
    assert np.isfinite(v).all() and (v>=0).all()
    return v,central,total

def benchmark(age,method,contacts,geo):
    # Reuse another implementation that starts at coding TSSs from the ABC table.
    genes=pd.read_parquet(MAP/'annotated_genes.parquet',columns=['chrom','start','name','tbin'],use_threads=False)
    assert genes.index.equals(pd.RangeIndex(len(genes)))
    ref=genes.assign(idx=np.arange(len(genes))).rename(columns={'tbin':'bait'}).drop_duplicates(['chrom','bait'])
    m=geo.merge(ref[['chrom','bait','idx']],on=['chrom','bait'],validate='many_to_one')
    assert len(m)>.75*len(geo)
    offset=(m.partner-m.bait+200).to_numpy()
    assert offset.min()>=0 and offset.max()<=400
    for span,label in [(1,'central'),(3,'oe')]:
        path=DIRECT/f'{age}_{method}_{span}.npy'
        ref=np.load(path,mmap_mode='r')
        hist=ref[m.idx.to_numpy(),offset,:]
        new=contacts.pivot(index='key',columns='sample',values=label).loc[m.key,SAMPLES].to_numpy()
        assert np.isfinite(hist).all()
        np.testing.assert_allclose(hist,new,rtol=2e-6,atol=1e-8)
        yield [age,method,span,len(m),len(geo),np.max(abs(hist-new))]

def run(scope):
    data=pd.read_parquet(PUB/'sites.parquet',use_threads=False)
    d=data[data.scope.eq(scope)].drop_duplicates('key')[['key','chrom','bait','partner']].reset_index(drop=True)
    assert set(d.chrom)==set(SCOPE[scope])
    valid=valid_grids()
    print('scope',scope,'n pairs',len(d))
    stat=[];all_values=[]
    for age in AGES:
        for scheme in METHODS:
            anc=pd.read_parquet(DIRECT/f'{age}_{scheme}_weights.parquet',use_threads=False)
            expected=read(CRES/f'expected_{age}_{scheme}.tsv.gz')
            frames=[]
            for chrom,u in d.groupby('chrom',sort=False):
                info=anc[anc.chrom.eq(chrom)]
                assert np.array_equal(info.start,np.arange(len(info))*RES)
                q=expected[expected.chrom.eq(chrom)].copy()
                ok=valid[chrom]
                a,b=u.bait.to_numpy(),u.partner.to_numpy()
                assert ok[a].all() and ok[b].all()
                sh={k:shift_indices(u,ok,k) for k in CONTROL}
                for s in SAMPLES:
                    mat=np.load(MAP/f'maps/{age}_{s}_{chrom}.npy',mmap_mode='r')
                    assert mat.shape==(len(info),417)
                    w=info[s+'_weight'].to_numpy()
                    base=q[q['sample']==s].sort_values('distance_bp')
                    assert np.array_equal(base.distance_bp,np.arange(417)*RES)
                    exp=base.expected.to_numpy()
                    z=u[['key']].copy().assign(age=age,method=scheme,sample=s)
                    z['oe'],z['central'],z['raw']=extract(mat,w,exp,a,b)
                    z['coverage']=info[s+'_scaled'].to_numpy()[b]
                    assert z.coverage.min()>=.2 and z.coverage.max()<=4
                    for label,(r,v,good) in sh.items():
                        # Off-grid or masked offsets contribute no values. Keep identical valid offsets in all samples.
                        x=np.full(r.shape,np.nan)
                        x[good]=extract(mat,w,exp,r[good],v[good])[0]
                        z['bg_'+label]=np.nanmean(x,axis=1)
                    frames.append(z)
            value=pd.concat(frames,ignore_index=True)
            assert not value.isna().any().any()
            stat.extend(benchmark(age,scheme,value,d))
            all_values.append(value)
            print(age,scheme,len(value),'zero windows',value.raw.eq(0).sum(),'max direct discrepancy',stat[-1][-1])
    y=pd.concat(all_values,ignore_index=True)
    assert not y.duplicated(['key','age','method','sample']).any()
    y.to_parquet(PUB/f'lab_contacts_{scope}.parquet',index=False,compression='zstd')
    write(pd.DataFrame(stat,columns=['age','method','span','matched','total','max_absolute_difference']),TAB/f'pif_verified_{scope}.tsv')
    print('saved',hash_file(PUB/f'lab_contacts_{scope}.parquet'))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('scope',choices=list(SCOPE))
    run(parser.parse_args().scope)
