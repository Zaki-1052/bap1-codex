# reviews/audit_primary/inputs.py
"""Direct readers for primary Astra's two fixed strand panels and overlap weights."""
from pathlib import Path
from zipfile import ZipFile
from itertools import product
import hashlib
import json
import os
import platform
import numpy as np
import pandas as pd
import pyarrow as pa
import scipy

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]/'investigations'
WORK=Path(os.environ['WORK'])
pa.set_cpu_count(1)
pa.set_io_thread_count(1)


def record(path):
    h=hashlib.sha256(path.read_bytes()).hexdigest()
    print(path,h)
    return path


def tsv(name,**kwargs):
    return pd.read_csv(record(ROOT/name),sep='\t',**kwargs)


def save(frame,name):
    frame.to_csv(OUT/name,sep='\t',index=False,float_format='%.12g')


def read_panel():
    print(platform.python_version(),np.__version__,pd.__version__,pa.__version__,scipy.__version__)
    sites=pd.read_parquet(record(ROOT/'direction/results/em_panel.parquet'),use_threads=False)
    loci=tsv('evoc_strands/extract/sites.tsv.gz')
    assert len(sites)==211420 and sites.chrom.equals(loci.chrom)
    np.testing.assert_array_equal(sites.pos0+1,loci.base)
    np.testing.assert_array_equal(sites.start,(sites.pos0//500)*500)
    lib=tsv('acquisition/results/libraries.tsv').set_index('sample_id')
    bridge=tsv('cohorts/results/deep_EM_evoC.tsv')
    assert bridge.tag.nunique()==len(bridge)==24
    assert (bridge.groupby('sample').size()==3).all()
    labels=bridge[['sample','em_sample']].drop_duplicates().set_index('sample').em_sample
    assert labels.is_unique and labels.index.is_unique and len(labels)==8
    assert set(labels.index)==set(lib.index[lib.stage=='adult'])
    with ZipFile(record(ROOT/'evoc_strands/input/evoc_strands.zip')) as f:
        manifest=json.loads(f.read('manifest.json'))
        assert manifest['fields']==['num_mc','num_hmc','num_modc','num_c','num_total']
        assert manifest['layout']=='site, strand (+ then -), field, C order'
        evo={k:np.frombuffer(f.read(k+'.bin'),'<u2').reshape(len(sites),2,5).astype('i4') for k in lib.index}
    em={}
    with ZipFile(record(ROOT/'em_strands/input/cg_strands.zip')) as f:
        manifest=json.loads(f.read('manifest.json'))
        assert manifest['format']=='mm10_forward_C_1based_F_then_R_uint32_n_uint16_freqC_x100_le'
        for donor,k in labels.items():
            x=np.frombuffer(f.read(k+'.bin'),dtype=[('depth','<u4'),('pct','<u2')]).reshape(len(sites),2)
            depth=x['depth'].astype('i8')
            assert depth.max()<10000
            exact=depth*x['pct']
            nums=(exact+5000)//10000
            assert (2*abs(10000*nums-exact)<=depth).all()
            em[donor]=(nums,depth)
    n={k:z[:,:,2]+z[:,:,3] for k,z in evo.items()}
    for k,z in evo.items():
        assert np.all(z[:,:,2]>=z[:,:,0]+z[:,:,1]) and np.all(n[k]<=z[:,:,4])
    with np.load(record(WORK/'retained/sequence/profiles.npz')) as f:
        terms=['A','B','TM','D1']
        i=f['styles'].tolist().index('forward')
        cols=[f['labels'].tolist().index(v) for v in terms]
        profiles=f['profiles'][i][:,cols]
        words=[''.join(b[:3])+'CG'+''.join(b[3:]) for b in product('ACGT',repeat=6)]
        assert words==f['words'].tolist()
        ix={w:i for i,w in enumerate(words)}
        rc=[ix[w[::-1].translate(str.maketrans('ACGT','TGCA'))] for w in words]
        np.testing.assert_allclose(profiles.std(0),1,atol=1e-10)
        gap=profiles-profiles[rc]
    design=np.column_stack([np.ones(len(sites)),gap[sites.code],gap[sites['shift']][:,[0,2]]])
    assert np.isfinite(design).all()
    return sites,lib,evo,n,em,design


def screens(lib):
    for e,a,sex in product([1,2],[1,2],['F','M']):
        measured=lib[(lib.stage=='adult')&(lib.batch!=a)&(lib.sex.str[0].str.upper()==sex)]
        assert len(measured)==2
        ids=[measured.index[measured.condition==gt].item() for gt in ['control','mutant']]
        yield str(e)+str(a),sex,ids
