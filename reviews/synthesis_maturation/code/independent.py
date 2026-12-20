# reviews/synthesis_maturation/code/independent.py
"""Direct slicing of each band and alternate weight source. Also extend the normal reference panel to 79 weeks."""
from model import *
import h5py
from compare import BOOT, summary
from scipy import stats

HENAMES=['weeks7a','weeks7b','weeks79a','weeks79b']
def reread():
    p,w=definitions()
    prior=par(R/'investigations/masking/results/rematch_ub_6_windows.parquet')
    prior=prior[prior.scenario.eq('read_only')].copy()
    prior['assignment']='w'+prior.early.astype(str)+prior.adult.astype(str)+prior.test_sex
    k=prior.merge(p[['chrom','start']].reset_index(),on=['chrom','start'],validate='many_to_one')
    k=k[['row','assignment','arm','weight']]
    v=w[w.comparison.eq('raw_U')].copy()
    assert set(k.row)==set(v.row)
    test=k.merge(v,on=['row','assignment'],validate='one_to_one')
    assert len(test)==len(v)==len(k) and np.array_equal(test.arm,test.group)
    np.testing.assert_array_equal(test.weight_x,test.weight_y)
    p=p.loc[p.index.isin(k.row)]
    age=read(A/'TAB_sources.tsv')
    names=age[age.assay.eq('WGBS')]
    assert names.week.tolist()==[7,7,79,79] and names.rep.tolist()==[1,2,1,2]
    files=read(R/'investigations/direction/results/files_WGBS.tsv').set_index('sample')
    he=[]
    for g in names.gsm:
        f=W/'direction'/f'{g}.npz'
        check(f,files.at[g,'sha256'])
        he.append(f)
    atlas=W/'atlas/dyads'
    with np.load(atlas/'coordinates.npz') as h:
        keys=h['all_cg'][h['keep']]
    q=[]
    reports=read(A/'tiles.tsv').set_index('chrom')
    for i,c in enumerate(CHROM,1):
        regions=p[p.chrom==c]
        with np.load(W/'mixture_critique/mapped'/f'{c}.npz') as u:
            pos=u['pos10'].astype('i8')
            freqs=u['counts']
        # Direct integer extraction from the updated quantification grid.
        with np.load(W/'cg'/f'{c}.npz') as a:
            source=a['pos']
        ix=source.searchsorted(pos)
        np.testing.assert_array_equal(source[ix],pos)
        keep=np.zeros(len(pos),bool)
        spans=[]
        for row,rec in regions.iterrows():
            for zone,(lo,hi) in BANDS.items():
                b=rec.center
                bb=np.searchsorted(pos,[b-hi,b-lo,b+lo,b+hi])
                ids=np.r_[bb[0]:bb[1],bb[2]:bb[3]]
                assert len(ids)>0 and np.all((np.abs(pos[ids]-b+.5)>lo)&(np.abs(pos[ids]-b+.5)<hi))
                keep[ids]=True
                spans.append((row,zone,ids))
        selected=pos[keep]
        e=[]
        for stage in ['P12','adult']:
            with np.load(W/'quant'/stage/f'{c}.npz') as g:
                arrays=g['raw'][ix[keep]]
                v=arrays[:,:,2]
                e.append(100.*v/(v+arrays[:,:,3]))
        raw=np.column_stack(e)
        assert np.isfinite(raw).all()
        b=keys.searchsorted(i*SHIFT)
        cells=[]
        np.testing.assert_array_equal(keys[b:b+len(source)][(keys[b:b+len(source)]<(i+1)*SHIFT)].size,(keys.searchsorted((i+1)*SHIFT)-b))
        ids=keys.searchsorted(i*SHIFT+selected)
        np.testing.assert_array_equal(keys[ids],i*SHIFT+selected)
        for cat in SOURCES[:7]:
            x=[]
            for half in [0,1]:
                with h5py.File(atlas/f'{cat}_{half}.h5') as h:
                    x.append(h['reads'][ids.min():ids.max()+1].astype('i4')[ids-ids.min()])
            cells.append(point_rates(sum(x)))
        active=freqs[keep]
        sparse=active[:,:,1].min(1)<5
        f=point_rates(active)
        f[sparse]=np.nan
        hevalues=[]
        for file in he:
            with np.load(file) as h:
                x=h[c]
                assert len(x)==len(pos)
                y=x[keep].sum(axis=1,dtype='i8')
                a=point_rates(y)
                a[y[:,1]<3]=np.nan
                hevalues.append(a)
        vals=np.column_stack([raw,f]+cells+hevalues)
        common=vals[:,list(range(19))+list(range(25,29))]
        masks=[('c1_depth5',vals[:,:19]),('c7_depth5',vals[:,:25]),('he',common)]
        col=[f'T{j}' for j in range(16)]+AGES+SOURCES[:7]
        for tag,a in masks:
            columns=col[:19]+HENAMES if tag=='he' else col[:a.shape[1]]
            valid=np.all(np.isfinite(a),axis=1)
            for row,zone,t in spans:
                indices=np.searchsorted(selected,pos[t])
                use=indices[valid[indices]]
                if not len(use):continue
                value=a[use].mean(axis=0)
                q.append(dict(row=row,chrom=i,band=zone,source=tag,n=len(use),**dict(zip(columns,value))))
        print('slices',c,len(regions),len(spans))
    v=pd.DataFrame(q)
    archived=par(KEEP/'cg.parquet').set_index(['coverage','row'])
    for tag in ['c1_depth5','c7_depth5']:
        for band in BANDS:
            data=v[(v.source==tag)&(v.band==band)].set_index('row')
            columns=[k for k in col if data[k].notna().all()]
            expected=archived.loc[tag].loc[p.index]
            expected=expected[expected[band+'_n']>0]
            assert set(expected.index)==set(data.index)
            test=expected.loc[data.index,[band+'_'+k for k in columns]].to_numpy()
            gap=np.abs(test-data[columns].to_numpy()).max()
            print('independent site check',tag,band,len(data),gap)
            assert gap<1.e-5
    v.to_parquet(KEEP/'verification.parquet',index=False)
    k.to_parquet(KEEP/'verification_weights.parquet',index=False)

if __name__=='__main__':reread()
