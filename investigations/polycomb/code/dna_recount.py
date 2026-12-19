# investigations/polycomb/code/dna_recount.py
"""Audit the same K36-oriented windows against the late-output quant export and exact P12 counts."""
from side_evidence import *
from regional_grid import positions as tile_offsets
from scipy.sparse import csr_matrix
import pysam, json

DATA=RET/'quant'
DATA.mkdir(exist_ok=True)
AUDIT=R/'investigations/counts/results'
NAMES=['num_mC','num_hmC','num_modC','num_C','num_total']
ASPECTS=['mc','hmc','full','unknown','depth','excluded']
MODES=['legacy','legacy_kept','equal','pooled','mean10','each5','each5_80']
REGIONS=['inner','near','outer']

def windows():
    roots=read(TAB/'joint_sites_all.tsv.gz')[['landmark','chrom','center']]
    core=center_window(roots,4001).assign(region='center',side='both')
    locations=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center']]
    assert locations.landmark.is_unique and len(locations)==4437 and locations.landmark.isin(core.landmark).all()
    blocks=[core]
    for k in REGIONS:
        for side in ['left','right']:
            a,b=tile_offsets(k,side)
            coord=locations.center//1000
            d=locations.assign(start=(coord+a)*1000,end=(coord+b)*1000,region=k,side=side)
            assert d.start.ge(0).all() and d.end.le(d.chrom.map(LENGTHS)).all()
            blocks.append(d)
    out=pd.concat(blocks,ignore_index=True)
    assert not out.duplicated(['landmark','region','side']).any()
    return out

def archive(chrom,info,metadata):
    path=W/'retained/quant/adult'/f'{chrom}.npz'
    assert hash_file(path)==info.sha256
    with np.load(C/f'{chrom}.npz') as f:
        pos=f['pos']
        rates=f['rates']
        assert f['sample_id'].tolist()==metadata.sample_id.to_list()
    old=(rates>=0).all(axis=(1,2))
    assert old.sum()==info.old_all and np.all(np.diff(pos)>0)
    stages=[];hashes=[]
    for stage in ['P12','adult']:
        name=W/'retained/quant'/stage/f'{chrom}.npz'
        with np.load(name) as f:
            assert f['sample_id'].tolist()==metadata.loc[metadata.stage.eq(stage),'sample_id'].to_list()
            assert f['fields'].tolist()==NAMES
            v=f['raw']
            assert v.shape==(len(pos),8,5) and v.min()>=0 and v.dtype==np.int32
            depth=v[:,:,2]+v[:,:,3]
            assert depth.min()>=0 and (v[:,:,2]>=v[:,:,0]+v[:,:,1]).all() and (depth<=v[:,:,4]).all()
            visible=(depth>0).all(axis=1)
            if stage=='P12':assert visible[old].all()
            else:assert (old&~visible).sum()==info.absent_adult_new and visible.sum()==info.adult_new
            stages.append(v)
            hashes.append(dict(chrom=chrom,stage=stage,file=name,sha256=hash_file(name)))
    return pos,rates,old,visible,stages,hashes

def verify_export(chrom,d,stages,metadata,pos,old):
    # Independent tabix checks of complete sampled intervals, before applying any incidence weighting.
    use=d[(d.region=='center')|((d.region=='outer')&d.side.eq('right'))]
    count=0
    for area,part in use.groupby('region'):
        r=part.iloc[len(part)//2]
        where=np.flatnonzero((pos>=r.start)&(pos<r.end)&old)
        assert len(where)>0
        for j,s in enumerate(metadata.sample_id.iloc[8:]):
            path=P/'quant_CG_adult'/(s+'.genome.modc_quant.tsv.gz')
            with pysam.TabixFile(str(path)) as tab:
                values={}
                for row in tab.fetch(chrom[3:],max(0,int(r.start)-2),int(r.end)+2):
                    name,a,mod,m,h,c,n,strand=row.split('\t')
                    assert strand=='.' and name==chrom[3:]
                    key=int(a)-1
                    assert key not in values
                    values[key]=list(map(int,[m,h,mod,c,n]))
            expected=np.array([values.get(k,[0]*5) for k in pos[where]])
            np.testing.assert_array_equal(expected,stages[1][where,j])
            count+=len(where)
    return count

def matrix(pos,d):
    a,b=np.searchsorted(pos,d.start),np.searchsorted(pos,d.end)
    delta=np.zeros(len(pos)+1,dtype=int)
    np.add.at(delta,a,1)
    np.add.at(delta,b,-1)
    keep=np.flatnonzero(np.cumsum(delta)[:-1]>0)
    u=np.searchsorted(keep,a)
    n=b-a
    offsets=np.r_[0,np.cumsum(n)]
    ids=np.repeat(u-offsets[:-1],n)+np.arange(offsets[-1])
    grid=csr_matrix((np.ones(len(ids)),ids,offsets),shape=(len(d),len(keep)))
    assert grid.has_sorted_indices and np.all(np.asarray(grid.sum(axis=1)).ravel()==n)
    return grid,keep

def one(chrom,d,info,metadata):
    pos,rates,old,visible,stages,hashes=archive(chrom,info,metadata)
    checks=verify_export(chrom,d,stages,metadata,pos,old)
    # First restrict to former shared CpGs, then work only on dyads touched by the fixed windows.
    all_sites=np.flatnonzero(old)
    grid,ix=matrix(pos[old],d)
    ids=all_sites[ix]
    x=np.concatenate([a[ids] for a in stages],axis=1).astype('f8')
    del stages
    original=rates[ids]/1000.
    assert np.isfinite(original).all() and original.min()>=0
    m,h,mod,c,total=[x[:,:,k] for k in range(5)]
    dep=mod+c
    ok=visible[ids]
    assert np.array_equal(ok,(dep>0).all(axis=1))
    n=np.where(ok[:,None],dep,1.)
    missing=~ok
    mismatch=(np.abs(original[:,8:]-x[:,8:,:2]/n[:,8:,None])>.000501).any(axis=(1,2))&ok
    low=dep[:,8:].min(axis=1);high=dep[:,8:].max(axis=1)
    mask={'legacy':np.ones(len(ids),bool),'legacy_kept':ok,'equal':ok,'pooled':ok,
          'mean10':ok&(dep[:,8:].mean(axis=1)>=10),'each5':ok&(low>=5),'each5_80':ok&(low>=5)&(high<=80)}
    rng=np.random.default_rng(770110+int(chrom[3:]))
    test=np.sort(rng.choice(len(d),min(16,len(d)),replace=False))
    archive_check=[]
    out={}
    for mode,selected in mask.items():
        z=grid.multiply(selected.astype('f8')[None,:]).tocsr()
        z.eliminate_zeros()
        den=np.asarray(z.sum(axis=1)).ravel()
        seen=den>0
        valid=np.maximum(den[:,None],1)
        if mode.startswith('legacy'):
            vals={'mc':z@original[:,:,0]/valid,'hmc':z@original[:,:,1]/valid}
            present=np.stack(list(vals.values()),axis=2)
        else:
            if mode=='pooled':
                a=z@dep
                fraction=lambda raw:(z@raw)/np.maximum(a,1)
            else:
                fraction=lambda raw:(z@(raw/n))/valid
            vals={'mc':fraction(m),'hmc':fraction(h),'full':fraction(mod),'unknown':fraction(mod-m-h),
                  'depth':(z@dep)/valid,'excluded':(z@(total-dep))/valid}
            present=np.stack([vals[k] for k in ['mc','hmc','full','unknown']],axis=2)
            assert np.isfinite(present).all() and present.min()>=0 and present.max()<=1+1.e-12
            np.testing.assert_allclose(vals['full'],vals['mc']+vals['hmc']+vals['unknown'],atol=1e-12)
        for j in test:
            # Per-region direct indexing checks the compression of target positions and weighting.
            raw=np.flatnonzero((pos[ids]>=d.start.iat[j])&(pos[ids]<d.end.iat[j])&selected)
            assert len(raw)==den[j]
            if not len(raw):continue
            if mode.startswith('legacy'):truth=original[raw].mean(axis=0)
            elif mode=='pooled':truth=x[raw,:,:3].sum(axis=0)/dep[raw].sum(axis=0)[:,None]
            else:truth=(x[raw,:,:3]/dep[raw,:,None]).mean(axis=0)
            np.testing.assert_allclose(truth,present[j,:,:truth.shape[1]],atol=1.e-12)
            archive_check.append((mode,int(j),len(raw)))
        blocks=[]
        info0=d.assign(ncg=den.astype(int),mismatch=(z@mismatch.astype(float)).astype(int))
        for field,v in vals.items():
            v[~seen]=np.nan
            blocks.append(pd.DataFrame(v,columns=[field+'_'+s for s in metadata.sample_id],index=d.index))
        out[mode]=pd.concat([info0,*blocks],axis=1)
    record=dict(chrom=chrom,n_positions=old.sum(),n_uncovered=int((old&~visible).sum()),n_intervals=len(d),
                covered_by_windows=len(ids),lost_distinct=int(missing.sum()),lost_occurrences=int((grid@missing).sum()),
                mismatch_distinct=int(mismatch.sum()),mismatch_occurrences=int((grid@mismatch).sum()),
                direct_checks=len(archive_check),tabix_positions=checks)
    return record,out,hashes

def main():
    d=windows()
    audit=read(AUDIT/'aligned.tsv').set_index('chrom')
    m=qc_samples()
    assert len(d)==31374 and m.stage.tolist()==['P12']*8+['adult']*8
    assert m.sample_id.equals(read(TAB/'side_dna_samples.tsv').sample_id)
    logs=[];inputs=[];files=[]
    tables={k:[] for k in MODES}
    for chrom in AUTO:
        q=d[d.chrom.eq(chrom)].copy()
        rec,parts,hashes=one(chrom,q,audit.loc[chrom],m)
        logs.append(rec)
        inputs.extend(hashes)
        for k,y in parts.items():tables[k].append(y)
        print(rec,flush=True)
    summary=pd.DataFrame(logs)
    assert summary.n_positions.sum()==18698755 and summary.n_uncovered.sum()==27
    for k,v in tables.items():
        tab=pd.concat(v).sort_index()
        pd.testing.assert_frame_equal(tab[d.columns],d)
        f=DATA/(k+'.parquet')
        tab.to_parquet(f,index=False,compression='zstd')
        files.append(dict(mode=k,retained=f,sha256=hash_file(f),bytes=f.stat().st_size))
    write(summary,TAB/'quant_regions_check.tsv')
    write(pd.DataFrame(inputs),TAB/'quant_regions_inputs.tsv')
    write(pd.DataFrame(files),TAB/'quant_regions_retained.tsv')
    print(summary.sum(numeric_only=True),flush=True)
if __name__=='__main__':main()
