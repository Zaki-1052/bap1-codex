# investigations/evoc_strands/check.py
"""Audit two real 6-base stores and exercise the export end-to-end.

The emulated genomic strand split is for software testing only. It cannot
supply a biological result. Temporary ZIPs are private and disposable.
"""
import sys,json,os,csv,gzip,tempfile,subprocess
from zipfile import ZipFile
from pathlib import Path
import numpy as np
import zarr
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home/'extract'))
import evoc_panel as ex

work=Path(os.environ['WORK'])
research=Path(os.environ['RESEARCH'])
area=Path(os.environ['REPOS'])/'mariner_hi-c/biomodal'
adult=area/'upstream/duet-1.5.0_evoC_Bap1_run_6bp/controls/zarr_store'
standard=area/'downstream/modality/example/E14-example/E14_chromosome_19.zarrz'


def reject(f,*args):
    try:f(*args)
    except ValueError as err:
        print('rejected as expected',str(err),flush=True)
        return
    raise AssertionError('invalid input was accepted')


def real(path,plasmid):
    print('real store',path,ex.sha(path),flush=True)
    with zarr.ZipStore(str(path),mode='r') as store:
        a=zarr.open_group(store=store,mode='r')['arrays']
        meta=ex.describe(a)
        print(meta,flush=True)
        assert meta['basis']==0
        c='pUC19' if plasmid else '1'
        loc=np.flatnonzero((a['strand'][:]=='+')&(a['contig'][:]==c))
        if not plasmid:loc=loc[::29]
        pp=a['ref_position'][:][loc]
        assert len(pp)==173 if plasmid else len(pp)>20000
        q={c:np.column_stack([pp,np.arange(len(pp))])}
        order=np.arange(len(meta['samples']))[::-1]
        y=ex.select(a,q,order,meta,block=997 if plasmid else 99999)
        assert y.shape==(len(pp),2,len(order),5)
        i=np.ravel(np.column_stack([loc,loc+1]))
        np.testing.assert_array_equal(a['ref_position'][:][i].reshape(-1,2)[:,1],pp+1)
        for j,k in enumerate(ex.FIELDS):
            values=a[k][:][i][:,order]
            np.testing.assert_array_equal(y[:,:,:,j].reshape(-1,len(order)),values)
        print('direct extraction agrees',y.shape,flush=True)
        if plasmid:
            f=research/'investigations/assay_qc/puc19_cg.tsv.gz'
            with gzip.open(f,'rt') as t:
                rows={(r['sample_id'],int(r['puc19_pos0'])):r for r in csv.DictReader(t,delimiter='\t')
                     if r['release']=='current'}
            assert len(rows)==346*8
            for p,j in q[c]:
                for strand in (0,1):
                    for new,old in enumerate(order):
                        sample=meta['samples'][old]
                        r=rows[sample,p+strand]
                        m,h,b,u,total=map(int,y[j,strand,new])
                        assert [m,h,b,b+u]==[int(r[k]) for k in ['mc','hmc','modc','denominator']]
            print('matched all 346 x 8 independent BAM-derived strand measurements',flush=True)
            bad={c:q[c].copy()}
            bad[c][-1,0]+=1
            reject(ex.select,a,bad,order,meta)
            reject(ex.open_source,path,dict(samples=['wrong']))


def fixture(path,meta,query,seed):
    # Preserve paired totals from the prior unstranded releases and
    # deliberately allocate them asymmetrically for a technical test.
    rng=np.random.default_rng(seed)
    length=sum(map(len,query.values()))
    y=np.zeros((length,8,5),'i4')
    pos=np.zeros(length,'i8')
    chrom=np.full(length,'','U5')
    for c,t in query.items():
        source=work/'retained/quant'/meta['stage']/(c+'.npz')
        with np.load(work/'retained/cg'/(c+'.npz')) as x:p=x['pos']
        j=p.searchsorted(t[:,0])
        np.testing.assert_array_equal(p[j],t[:,0])
        with np.load(source) as f:
            assert list(f['sample_id'])==meta['samples']
            y[t[:,1]]=f['raw'][j]
        pos[t[:,1]]=p[j]
        chrom[t[:,1]]=c if seed%2 else c[3:]
    # Partition the disjoint cells, then rebuild the reported margins.
    v=y.copy()
    v[:,:,4]-=y[:,:,2]+y[:,:,3]
    v[:,:,2]-=y[:,:,:2].sum(2)
    assert v.min()>=0
    f=rng.binomial(v,.45)
    f[:,:,2]+=f[:,:,:2].sum(2)
    f[:,:,4]+=f[:,:,2]+f[:,:,3]
    truth=np.stack([f,y-f],axis=1).astype('<u4')
    order=rng.permutation(8)
    row=np.arange(length*2)
    # Reverse the order of many strand pairs and use odd block lengths.
    flip=rng.random(length)<.55
    row.reshape(-1,2)[flip]=row.reshape(-1,2)[flip,::-1]
    with zarr.ZipStore(str(path),mode='w') as store:
        a=zarr.group(store=store).create_group('arrays')
        a.attrs.update(dict(context='CG',coordinate_basis=seed%2,ref_name='test only'))
        a.array('sample_id',np.array(meta['samples'])[order])
        a.array('strand',np.tile(['+','-'],length)[row],chunks=(8129,))
        a.array('ref_position',(pos[row//2]+row%2+seed%2).astype('<u4'),chunks=(8129,))
        a.array('contig',chrom[row//2],chunks=(8129,))
        for i,k in enumerate(ex.FIELDS):
            a.array(k,truth[row//2,row%2,:,i][:,order],chunks=(8129,8))
    return truth


if __name__=='__main__':
    print('versions',sys.version,zarr.__version__,np.__version__)
    store,=adult.glob('*.zarrz')
    real(store,True)
    real(standard,False)
    if '--technical' in sys.argv:sys.exit(0)
    spec,query=ex.decode_panel()
    with tempfile.TemporaryDirectory(dir=work/'scratch/evoc_strands') as tmp:
        dest=Path(tmp)
        tests={}
        cmd=[sys.executable,'-B',str(home/'extract/evoc_panel.py')]
        for j,meta in enumerate(spec['datasets']):
            f=dest/f'input{j}.zarrz'
            tests[meta['stage']]=fixture(f,meta,query,1208+j)
            cmd.extend(['--early' if j else '--adult',str(f)])
        f=dest/'evoc_strands.zip'
        subprocess.run(cmd+['--list'],cwd=tmp,check=True)
        assert not f.exists()
        subprocess.run(cmd,cwd=tmp,check=True)
        print('technical example',f.stat().st_size,flush=True)
        with ZipFile(f) as z:
            assert len(z.namelist())==17
            note=json.loads(z.read('manifest.json'))
            for dataset,info in zip(note['datasets'],spec['datasets'],strict=True):
                assert dataset['stage']==info['stage']
                for j,r in enumerate(dataset['records']):
                    assert r['sample']==info['samples'][j] and r['match']
                    raw=z.read(r['sample']+'.bin')
                    x=np.frombuffer(raw,r['dtype']).reshape(-1,2,5)
                    np.testing.assert_array_equal(x,tests[dataset['stage']][:,:,j])
        before=ex.sha(f)
        redo=subprocess.run(cmd,cwd=tmp,capture_output=True)
        assert redo.returncode!=0 and b'Choose a fresh' in redo.stderr and before==ex.sha(f)
        print('all 16 samples, count identities, mixed contigs, odd chunk boundaries, reversed rows, no overwrite verified')
