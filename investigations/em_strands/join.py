# investigations/em_strands/join.py
"""Assemble independent genomic predictors at the published, sampled CpGs.

Held-out lab and external measurements need different coordinate registries.
Confirm every site against the original before indexing.
"""
from release import *
import pyarrow.parquet as pq
from time import monotonic
sys.path.insert(0,str(DNA))
import paired as ref
import grid
from cross_assembly import matches

KEEP=W/'retained/em_strands'
MIX=R/'reviews/mixture_critique/results'
ORIENTATION=W/'retained/direction'
COUNTS=W/'retained/quant'
ROOT=R/'investigations/acquisition/results'
EXPERIMENTS=['WGBS','TAB','Li39','Li0']


def studies(include_zero=False):
    lookup={}
    s=ref.pub.independent.control_meta()
    for stage in EXPERIMENTS:
        if stage=='Li0' and not include_zero:continue
        if stage.startswith('Li'):
            t=read(DNA/('results/files_li_'+('P0' if stage=='Li0' else 'P39')+'.tsv'))
            expected=ref.pub.LI[4:] if stage=='Li0' else ref.pub.LI[:4]
            assert t.gsm.tolist()==expected
            ref_files=[ORIENTATION/'Li'/(k+'.npz') for k in expected]
        else:
            t=read(DNA/f'results/files_{stage}.tsv')
            expected=s[s.assay==stage].gsm.tolist()
            assert list(t['sample'])==expected
            ref_files=[ORIENTATION/(k+'.npz') for k in expected]
        assert all(hash_file(p)==h for p,h in zip(ref_files,t.sha256,strict=True))
        lookup[stage]=ref_files
    return lookup


def count_at(paths,c,i):
    signals=[]
    for f in paths:
        with np.load(f) as z:signals.append(z[c][i])
    out=np.stack(signals,axis=1).astype('i4')
    assert out.shape==(len(i),len(paths),2,2) and (out>=0).all() and (out[...,0]<=out[...,1]).all()
    return out


def age(c,positions,row):
    with np.load(C/(c+'.npz')) as grid:refpos=grid['pos']
    i=refpos.searchsorted(positions)
    np.testing.assert_array_equal(refpos[i],positions)
    raw=[];labels=[];metadata=read(ROOT/'libraries.tsv')
    for stage in ['P12','adult']:
        file=COUNTS/stage/(c+'.npz')
        assert hash_file(file)==row[stage.lower()]
        with np.load(file) as t:
            assert list(t['fields'])==['num_mC','num_hmC','num_modC','num_C','num_total']
            labels+=list(t['sample_id'])
            raw.append(t['raw'][i,:,:4])
    assert labels==metadata.sample_id.tolist()
    counts=np.concatenate(raw,axis=1)
    assert np.all(counts>=0) and np.all(counts[:,:,2]>=counts[:,:,:2].sum(2))
    assert np.min(counts[:,:,2:].sum(2))>0
    return counts


def laas(c,loc,ix,meta):
    f=W/'retained/mixture_critique/mapped'/(c+'.npz')
    assert hash_file(f)==meta.at[c,'sha256']
    with np.load(f) as z:
        np.testing.assert_array_equal(z['pos10'],loc)
        assert list(z['ages'])==['P7','P21']
        cnt=z['counts'][ix]
        ok=z['strand'][ix]!=0
    assert np.all(cnt[...,0]<=cnt[...,1]) and np.all(cnt[~ok]==0)
    return cnt


def create(tag):
    files=studies(tag=='both')
    table,em,dep,pct=decode()
    sheets=read(ROOT/'tiles.tsv').set_index('chrom')
    meta=read(MIX/'mapped_files.tsv').set_index('chrom')
    info=[];objects=[]
    for c,x in table.groupby('chrom',sort=False):
        t=monotonic()
        loc,code,shift,more=grid.get(c)
        i=loc.searchsorted(x.pos0)
        np.testing.assert_array_equal(loc[i],x.pos0)
        np.testing.assert_array_equal(code[i],x.code)
        np.testing.assert_array_equal(shift[i],x['shift'])
        z=dict(pos=loc[i],index=i,chrom=np.full(len(i),int(c[3:]),dtype='i2'),
             same_mm9=matches(c)[i],nano=ref.nanopore(c,loc,i),
             evo=age(c,loc[i],sheets.loc[c]),laas=laas(c,loc,i,meta))
        for stage,inputs in files.items():
            h=count_at(inputs,c,i)
            if stage=='TAB':h=h.reshape(-1,4,2,2,2).sum(axis=2,dtype='i4')
            z[stage]=h
        objects.append(z)
        info.append(dict(chrom=c,dyads=len(i),same9=z['same_mm9'].sum(),
              same_WGBS=(z['WGBS'][:,:,:,1].min((1,2))>0).sum(),same_Li=(z['Li39'][:,:,:,1].min((1,2))>0).sum(),
              same_nano=(z['nano'][...,:3].sum(-1).min((1,2))>=5).sum(),same_laas=(z['laas'][:,:,1].min(1)>=5).sum()))
        print(c,info[-1],round(monotonic()-t,1),flush=True)
    z={k:np.concatenate([d[k] for d in objects]) for k in objects[0]}
    np.testing.assert_array_equal(z['pos'],table.pos0)
    assert np.all(np.diff(z['chrom'].astype('i8')*10**9+z['pos'])>1)
    dest=KEEP/f'strand_reference_{tag}.npz'
    h=ref.store(dest,z)
    write(pd.DataFrame(info),TAB/f'links_{tag}.tsv')
    write(pd.DataFrame([dict(name=dest.name,bytes=dest.stat().st_size,sha256=h,
       implementation=hash_file(Path(__file__)),registry=hash_file(PANEL))]),TAB/f'reference_{tag}.tsv')
    print('done',dest,dest.stat().st_size,h,flush=True)


def reference(tag='P39'):
    info=read(TAB/f'reference_{tag}.tsv').iloc[0]
    f=KEEP/info['name']
    assert info.sha256==hash_file(f) and info.registry==hash_file(PANEL)
    with np.load(f) as fields:return {k:fields[k] for k in fields.files}


if __name__=='__main__':
    from argparse import ArgumentParser
    p=ArgumentParser()
    p.add_argument('opt',choices=['P39','both'])
    create(p.parse_args().opt)
