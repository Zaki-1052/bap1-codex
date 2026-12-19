# investigations/evoc_strands/verify.py
"""Reconcile the returned two-strand release with the precomputed joint counts."""
import sys
from zipfile import ZipFile
from prepare import BASE, KIT, OLD, TABLES, COUNTS, ITEMS, metadata
from common import *
import json,struct
sys.path.insert(0,str(R/'investigations/em_strands'))
import release as em
import join
from trajectory import age_indices

OUTPUT=BASE/'results'
PANEL=BASE/'input/evoc_strands.zip'
PROOF='b113e161a59f2407d977e097e885c60fc74efca8ce2b2aa3b5656a2a1fcc949d'
HASH_SPEC='901aaf7980bf1bde8951a3c577db8938a5177fae66ab602fec4d265d2bc50bec'
STAGES=['P12','adult']
N=211420
MEASURED=['T','M','H','untyped']


def extract(save=False):
    assert hash_file(PANEL)==PROOF and PANEL.stat().st_size==16632765
    assert hash_file(KIT/'spec.json')==HASH_SPEC
    spec=json.loads((KIT/'spec.json').read_text())
    frame,x=em.panel()
    assert spec['fields']==ITEMS and spec['targets']==N==len(frame)
    assert hash_file(KIT/'sites.tsv.gz')==x['sha256']==spec['panel']
    assert list(frame.index)==list(range(N))
    libraries=read(TABLES/'libraries.tsv')
    assert libraries.offset.tolist()==list(range(16))
    proof=join.reference('P39')
    np.testing.assert_array_equal(proof['pos'],frame.pos0)
    np.testing.assert_array_equal(proof['chrom'],frame.chrom.str[3:].astype(int))
    results=[]
    arrays={}
    with ZipFile(PANEL) as f:
        assert sorted(f.namelist())==sorted([s+'.bin' for s in libraries.sample_id]+['manifest.json'])
        assert f.testzip() is None
        m=json.loads(f.read('manifest.json'))
        assert all(m[k]==spec[k] for k in ['fields','panel','targets'])
        assert m['script']==hash_file(KIT/'evoc_panel.py')
        assert m['layout']=='site, strand (+ then -), field, C order'
        for data,prior in zip(m['datasets'],spec['datasets'],strict=True):
            stage=data['stage']
            assert stage==prior['stage'] and data['source']==prior['file']
            header=data['header']
            assert header['reference']=='GRCm38' and header['context']=='CG' and header['basis']==0
            assert sorted(header['samples'])==sorted(prior['samples'])
            assert [r['sample'] for r in data['records']]==prior['samples']
            if save:
                q=metadata(stage)
                assert q['samples']==prior['samples'] and q['file']==prior['file']
            for name,rec,expected in zip(prior['samples'],data['records'],prior['expected'],strict=True):
                ix=libraries.index[libraries.sample_id==name].item()
                assert rec['dtype']=='<u2' and libraries.at[ix,'stage']==stage
                raw=f.read(name+'.bin')
                assert hashlib.sha256(raw).hexdigest()==rec['sha256'] and len(raw)==N*20
                z=np.frombuffer(raw,dtype=rec['dtype']).reshape(N,2,5).astype('i4')
                assert z.max()==rec['max_count'] and z.min()>=0
                for i in [0,19,66119,N-1]:
                    assert list(struct.unpack_from('<10H',raw,20*i))==z[i].ravel().tolist()
                c=z.sum(1,dtype='<u4')
                digest=hashlib.sha256(c.tobytes()).hexdigest()
                assert digest==expected==rec['merged_sha256'] and rec['match']
                np.testing.assert_array_equal(c[:,:4],proof['evo'][:,ix])
                typed=z[:,:,:2].sum(2)
                depth=z[:,:,2]+z[:,:,3]
                assert (typed<=z[:,:,2]).all() and (depth<=z[:,:,4]).all()
                assert (depth.sum(1)>0).all() and (depth.min(1)>0).sum()==rec['paired']
                arrays[name]=z
                row=dict(**rec,stage=stage,offset=ix,source=data['source'],bytes=data['source_bytes'],
                         n_rows=header['n'],source_column=header['samples'].index(name),reconciled=len(c),
                         plus=int((depth[:,0]>0).sum()),minus=int((depth[:,1]>0).sum()),
                         paired3=int((depth.min(1)>=3).sum()),paired5=int((depth.min(1)>=5).sum()),
                         plus_depth=int(depth[:,0].sum()),minus_depth=int(depth[:,1].sum()),
                         **dict(zip(ITEMS,c.sum(0))))
                results.append(row)
                if save:print(name,'all five sums agree',digest,'paired',rec['paired'],'>=3',row['paired3'],flush=True)
    y=np.stack([arrays[s] for s in libraries.sample_id],axis=1)
    assert y.shape==(N,16,2,5)
    if save:
        d=pd.DataFrame(results).sort_values('offset')
        write(d,OUTPUT/'libraries.tsv')
        (OUTPUT/'export_manifest.json').write_text(json.dumps(m,indent=2)+'\n')
        print('reconciled',N*16,'site by library by',len(ITEMS),'fields',N*16*len(ITEMS))
        print(d.groupby('stage')[ITEMS].sum())
        for r in [1,2,3,5]:
            k=(y[:,:,:,2:4].sum(3).min(2)>=r)
            print('minimum',r,'P12',k[:,:8].all(1).sum(),'adult',k[:,8:].all(1).sum(),'both',k.all(1).sum())
    return frame,libraries,y


def percentages(z):
    n=z[...,2]+z[...,3]
    typed=z[...,0]+z[...,1]
    q=np.stack([z[...,2],z[...,0],z[...,1],z[...,2]-typed],axis=-1)
    assert np.all((q>=0)&(q<=n[...,None]))
    value=np.divide(100.*q,n[...,None],out=np.full(q.shape,np.nan),where=n[...,None]>0)
    np.testing.assert_allclose(value[...,0],value[...,1:].sum(-1),atol=1.e-9)
    return value,n


if __name__=='__main__':extract(True)
