# investigations/direction/panel.py
"""Align previously selected windows with the oriented data for all normal changes."""
from strands import *
import populations as pop
from grid import pref
from cross_assembly import matches
from summarize import ORDER

NANO=R/'investigations/nanopore/results'
ON= W/'retained/nanopore'
LAB=REGISTRY/'windows.parquet'
WORD=['A','B','TM','TH','E1','E2','D1']
FIELDS=['H','M','C','del','fail','diff','nocall']
NANOS=[f'GSM{i}' for i in range(8582102,8582106)]
SCREENS=['gain','loss','gain_both','gain_neither','gain_ac','gain_ac_loss','loss_both','loss_neither','loss_ac','loss_ac_loss']
POP=[(label,k) for label in SCREENS for k in ORDER]
LABELS=[a+'_'+b for a,b in POP]
LOCATION=KEEP/'selected'
DRIVER=Path(__file__)


def accession(c,id):
    path=ON/id/f'{c}.npz'
    meta=read(NANO/(id+'_counts.tsv')).set_index('chrom')
    assert hash_file(path)==meta.loc[c,'sha256']
    with np.load(path) as f:
        assert list(f['fields'])==FIELDS and str(f['sample'])==id
        return f['counts']


def nanopore(c,pos,sub):
    path=ON/'map'/f'{c}.npz'
    meta=read(NANO/'mapping.tsv').set_index('chrom')
    assert hash_file(path)==meta.loc[c,'sha256']
    with np.load(path) as f:
        np.testing.assert_array_equal(f['pos10'],pos)
        status=f['strand'][sub]
    raw=np.stack([accession(c,id)[sub] for id in NANOS],axis=1)
    assert raw.shape==(len(sub),4,2,7)
    assert (raw[status==0]==0).all()
    return raw


def base_one(c,frames,hemeta):
    x,sets,pos,sub,g,code,shift,_=pop.prepare(c,frames)
    windows=np.column_stack([sets[k] for k in POP])
    use=windows.any(axis=1)[g]
    ix=sub[use]
    reg=g[use]
    loc=pos[ix]
    assert np.all(np.diff(loc)>0) and np.array_equal(loc//500,x.start.values[reg]//500)
    np.testing.assert_array_equal(np.unique(x.start.values[reg]),frames[0].loc[frames[0].chrom==c,'start'])
    nano=nanopore(c,pos,ix)
    valid=nano[:,:,:,:3].sum(3).min((1,2))>=5
    match=valid&(np.bincount(reg[valid],minlength=len(x))[reg]>=2)
    assert np.all(match<=valid)
    target=np.fromfile(GR/f'{c}_target.bin',dtype='<i4')
    i=target.searchsorted(loc)
    np.testing.assert_array_equal(target[i],loc)
    values,depth=pub.he(c,hemeta,i)
    lab=pop.laboratory(pos,ix,c).reshape(-1,16,5)
    coverage=matches(c)[ix]
    assert np.isfinite(values[depth.min(1)>0]).all()
    return dict(pos=loc.astype('i4'),region=x.start.values[reg].astype('i4'),
                chrom=np.full(len(reg),int(c[3:]),dtype='u1'),code=code[use],shift=shift[use],grid=ix.astype('i4'),
                masks=windows[reg],lab=lab.astype('f4'),he=values.astype('f4'),depth=depth.astype('u4'),
                exact=coverage,nano=nano,nano_main=match)


def store(path,z):
    np.savez_compressed(path,**z)
    with np.load(path) as f:
        for nm,v in z.items():np.testing.assert_array_equal(f[nm],v)
    return hash_file(path)


def base():
    LOCATION.mkdir(exist_ok=True,parents=True)
    hemeta=pub.independent.control_meta()
    frames=pop.regions()
    assert read(NANO/'samples.tsv')['sample'].tolist()==NANOS
    sources=[DRIVER,Path(pop.__file__),LAB,REGISTRY/'TAB_grid.tsv',REGISTRY/'tiles.tsv',
        NANO/'mapping.tsv',pub.TAB/'cross_assembly.tsv',pub.TAB/'grid.tsv',pub.TAB/'profile_hash.tsv',
        *[NANO/f'{tag}_counts.tsv' for tag in NANOS]]
    digest={p.name:hash_file(p) for p in sources}
    items=[]
    for c in AUTO:
        t=monotonic()
        path=LOCATION/f'{c}.npz'
        status=path.with_suffix('.json')
        if status.exists():
            state=json.loads(status.read_text())
            assert state['inputs']==digest and hash_file(path)==state['product']['sha256']
            rec=state['product']
        else:
            z=base_one(c,frames,hemeta)
            h=store(path,dict(**z,labels=np.asarray(LABELS)))
            rec=dict(chrom=c,windows=int(len(np.unique(z['region']))),dyads=len(z['pos']),
                     nano=int(z['nano_main'].sum()),exact=int(z['exact'].sum()),
                     bytes=path.stat().st_size,sha256=h)
            state=dict(inputs=digest,product=rec)
            tmp=status.with_suffix('.partial');tmp.write_text(json.dumps(state,indent=2));tmp.replace(status)
        print(c,rec['windows'],rec['dyads'],rec['nano'],round(monotonic()-t,1),flush=True)
        items.append(rec)
    out=pd.DataFrame(items)
    assert out.windows.sum()==131550
    assert out.nano.sum()==read(NANO/'age_sites.tsv').dyads.item()
    write(out,TAB/'common.tsv')
    print(out.sum(numeric_only=True).to_dict())


def index(which):
    d=read(TAB/f'files_{which}.tsv')
    for rec in d.itertuples():
        path=KEEP/f'{rec.sample}.npz'
        assert hash_file(path)==rec.sha256
    return d['sample'].tolist()


def data(fields=None,stages=()):
    # Retain generation order for all arrays. T and H reported in percent.
    ref=read(TAB/'common.tsv').set_index('chrom')
    assert ref.index.tolist()==AUTO
    assays={tag:index(tag) for tag in stages}
    examples=[]
    for c in AUTO:
        path=LOCATION/f'{c}.npz'
        assert hash_file(path)==ref.at[c,'sha256']
        with np.load(path) as f:
            assert list(f['labels'])==LABELS
            row={k:f[k] for k in f.files if k!='labels' and (fields is None or k in fields)}
            ix=f['grid']
        for tag,ids in assays.items():
            mats=[]
            for name in ids:
                with np.load(KEEP/f'{name}.npz') as z:
                    mats.append(z[c][ix])
            mat=np.stack(mats,axis=1)
            assert mat.min()>=0 and (mat[:,:,:,0]<=mat[:,:,:,1]).all()
            if tag in ['WGBS','TAB'] and 'depth' in row:
                axis=(0 if tag=='WGBS' else 1)
                grouped=mat.sum(2,dtype='i8').reshape(len(ix),4,-1,2).sum(2)
                ok=row['exact']
                np.testing.assert_array_equal(grouped[ok,:,1],row['depth'][ok,axis::2])
                if 'he' in row:
                    a,b=grouped[ok,:,0],grouped[ok,:,1]
                    np.testing.assert_allclose(np.divide(100.*a,b,out=np.full(a.shape,np.nan),where=b>0),
                                              row['he'][ok,axis::2],rtol=1.e-6,atol=1.e-6,equal_nan=True)
            row[tag]=mat
        examples.append(row)
    out={key:np.concatenate([x[key] for x in examples]) for key in examples[0]}
    assert all(len(v)==ref.dyads.sum() for v in out.values())
    if 'masks' in out:out['sets']=dict(zip(POP,out.pop('masks').T))
    return out


def strand_profiles(code):
    words,comp,scores,risk=pref.load()
    np.testing.assert_allclose(scores[-2,comp],scores[-1],atol=1.e-12,rtol=1.e-12)
    delta=scores[-2]-scores[-1]
    assert np.allclose(delta[:,7:],0,atol=1.e-12)
    assert np.allclose(delta[comp],-delta,atol=1.e-12)
    # The score scale comes from the forward-strand activity across all
    # 4096 possible 8-mers. Do not rescale the difference itself.
    return delta[code,:7]


if __name__=='__main__':base()
