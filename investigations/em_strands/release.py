# investigations/em_strands/release.py
"""Verify Expanse delivery and return paired strand fractions on the frozen panel."""
from common import *
from zipfile import ZipFile
import json,sys,struct

STUDY=Path(__file__).resolve().parent
TAB=STUDY/'results'
DNA=R/'investigations/direction'
KIT=DNA/'external_check'
SOURCE=STUDY/'input/cg_strands.zip'
CONTROL=R/'investigations/assay_qc'
PANEL=DNA/'results/em_panel.parquet'
PROOFS={SOURCE:'ff7dab93e5788a15db3e032931d67f32f4343d01cadeebb7abebc2cf02ec7c7a',
 PANEL:'7c8ecb7c8f2fe9a7dd5fab61b6be2d2f73949e2e2c0817236e5967c3f1f70fdb',
 KIT/'panel.json':'7c7f56b6ad257956e9411694c1620b2f53dd03dcaa3cc6a90418df375b45d1fd'}
# Source bytes and paired calls in Zara's message in primary thread
# December 19 at 02:58:17 UTC.
EXPECTED={'ctrl_M1':(328571423,209956),'ctrl_M2':(338715775,210606),
          'ctrl_F1':(344469812,210680),'ctrl_F2':(347516890,210756),
          'mut_M1':(328709547,210281),'mut_M2':(407393840,211101),
          'mut_F1':(397085576,211064),'mut_F2':(339339258,210611)}
SAMPLES=list(EXPECTED)
PAIRS=['M1','M2','F1','F2']
SPLITS=['11','12','21','22']


def panel():
    for path,proof in PROOFS.items():assert hash_file(path)==proof,path
    assert SOURCE.stat().st_size==7377329
    frame=pd.read_parquet(PANEL,use_threads=False)
    check=read(KIT/'sites.tsv.gz')
    x=json.loads((KIT/'panel.json').read_text())
    assert x['sites']==211420==len(frame) and x['assembly']=='mm10'
    assert hash_file(KIT/'sites.tsv.gz')==x['sha256']
    assert np.array_equal(check.chrom,frame.chrom) and np.array_equal(check.base,frame.pos0+1)
    keys=frame.chrom.str[3:].astype('i8')*10**9+frame.pos0
    assert np.diff(keys).min()>=2 and np.all(frame.pos0//500*500==frame.start)
    assert (frame['tail']|frame.background).all()
    assert list(frame.chrom.unique())==AUTO and ((frame.code>=0)&(frame.code<4096)).all()
    assert [t['sample'] for t in x['libraries']]==SAMPLES
    return frame,x


def decode(emit=False):
    frame,spec=panel()
    cross=read(R/'investigations/cohorts/results/deep_EM_evoC.tsv')
    meta=read(R/'investigations/noncg/results/deep_meta.tsv').set_index('sample_id')
    assert cross.tag.nunique()==len(cross)==24
    control=read(CONTROL/'em_control_calls.tsv.gz',keep_default_na=False)
    out=[];depth=[];freq=[];fingerprints=[]
    with ZipFile(SOURCE) as z:
        assert z.testzip() is None and sorted(z.namelist())==sorted([s+'.bin' for s in SAMPLES]+['manifest.json'])
        m=json.loads(z.read('manifest.json'))
        assert m['script_sha256']==hash_file(KIT/'extract.py')
        assert m['panel_sha256']==spec['sha256'] and m['targets']==len(frame)
        assert m['format']=='mm10_forward_C_1based_F_then_R_uint32_n_uint16_freqC_x100_le'
        for label,record in zip(spec['libraries'],m['libraries'],strict=True):
            sample=label['sample']
            assert sample==record['sample']
            assert (record['source_bytes'],record['panel_paired'])==EXPECTED[sample]
            assert record['file']==label['prefix']+'_CpG.methylKit.gz'
            assert meta.loc[sample,'library']==label['prefix']
            cf=cross[cross.em_sample==sample]
            assert len(cf)==3 and cf.library.eq(label['prefix']).all()
            gt,pair=sample.split('_')
            assert cf.sex.eq(pair[0]).all() and cf.batch.eq(int(pair[1])).all() and cf.condition.eq(gt).all()
            assert cf.pilot.notna().sum()==int(pair[0]=='M')
            pos=control.loc[control['sample']==sample].sort_values('base')
            assert record['control_matches'] and record['control_rows']==len(pos)==346
            values=[[int(r.base),r.strand,int(r.coverage),int(round(r.freqC*100))] for r in pos.itertuples()]
            stamp=hashlib.sha256(json.dumps(values,separators=(',',':')).encode()).hexdigest()
            assert stamp==record['control_hash']==label['plasmid']
            fingerprints.append(stamp)
            b=z.read(sample+'.bin')
            assert record['records_sha256']==hashlib.sha256(b).hexdigest()
            assert len(b)==12*len(frame)
            slots=np.frombuffer(b,dtype=[('n','<u4'),('percentage','<u2')]).reshape(-1,2)
            n=slots['n'].astype('i8')
            p=slots['percentage'].astype('i8')
            for j in [0,2,171,4000,len(n)-1]:
                assert struct.unpack_from('<IHIH',b,12*j)==(n[j,0],p[j,0],n[j,1],p[j,1])
            assert np.all((p>=0)&(p<=10000)) and np.all(p[n==0]==0)
            valid=n>0
            assert valid.sum(0).tolist()==[record[k] for k in ['panel_forward','panel_reverse']]
            assert valid.all(1).sum()==record['panel_paired']
            # If n<10,000 the rounding interval admits at most one integer C count.
            c=np.rint(n*p/10000.).astype('i8')
            distance=np.abs(10000*c-n*p)
            failures=2*distance>n
            if emit:print(sample,'n_max',n.max(),'violations',failures.sum(),'potential ambiguity',(n>=10000).sum(),flush=True)
            assert not np.any(failures)
            for j,side in enumerate(['plus','minus']):
                d=n[:,j]
                out.append(dict(**record,sex=pair[0],batch=pair[1],genotype=gt,evoC=cf['sample'].unique().item(),
                    source_tag_ids=','.join(map(str,cf.tag)),strand=side,observed=int((d>0).sum()),
                    depth_mean=d[d>0].mean(),depth_median=np.median(d[d>0]),depth_max=d.max(),
                    ambiguous=int((d>=10000).sum()),panel_depth3=int((n.min(1)>=3).sum()),
                    total_calls=d.sum(),unique_c_calls=c[:,j][d<10000].sum(),
                    maximum_error_percent=np.max((distance[d>0,j]/d[d>0])/100)))
            depth.append(n);freq.append(p)
    assert len(set(fingerprints))==8
    n=np.stack(depth,axis=1)
    pct=np.stack(freq,axis=1)
    assert n.shape==(len(frame),8,2)
    c=np.rint(n*pct/10000.).astype('i8')
    v=np.divide(100.*c,n,where=n>0,out=np.full(n.shape,np.nan))
    # Preserve reported values at any depth where integer C is not guaranteed.
    v[n>=10000]=pct[n>=10000]/100.
    assert np.isfinite(v).sum()==np.sum(n>0)
    if emit:
        print('paired in all 8',(n.min((1,2))>0).sum(),'depth 3 in all 8',(n.min((1,2))>=3).sum())
        print('site groups',frame.groupby(['tail','background']).size())
        print('samples, panel, script, controls and rounding verified')
        write(pd.DataFrame(out),TAB/'export.tsv')
        (TAB/'export_manifest.json').write_text(json.dumps(m,indent=2)+'\n')
    return frame,v,n,pct


def compare_reference(t):
    import pysam
    from itertools import product
    table=np.array([''.join(b[:3])+'CG'+''.join(b[3:]) for b in product('ACGT',repeat=6)])
    with pysam.FastaFile(str(FA)) as fa:
        for chrom,x in t.groupby('chrom',sort=False):
            seq=fa.fetch(chrom).upper()
            s=[seq[i-3:i+5] for i in x.pos0]
            np.testing.assert_array_equal(np.array(s),table[x.code.values])
            shifted=[seq[i+18:i+21]+'CG'+seq[i+23:i+26] for i in x.pos0]
            np.testing.assert_array_equal(np.array(shifted),table[x['shift'].values])
            print('verified original mm10 and +21 words',chrom,len(x),flush=True)


if __name__=='__main__':
    x,*_=decode(True)
    compare_reference(x)
