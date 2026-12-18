# investigations/valleys/prepare.py
"""Pool counts only for defining regions in the control reference split."""
from common import *
import sys,hashlib
sys.path.insert(0,str(R/'investigations/assay_model'))
from pilot import count_matrix

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
KEEP=W/'retained/valleys'
ORDER=['P12_1','P12_2','adult_1','adult_2']


def main():
    samples=qc_samples()
    assert samples.stage.tolist()==['P12']*8+['adult']*8
    assert samples.condition.tolist()==(['control']*4+['mutant']*4)*2
    assert samples.sex.tolist()==(['female']*2+['male']*2)*4
    assert samples.batch.tolist()==[3]*8+[1,2]*4
    rows=[]
    for c in AUTO:
        store=[]
        levels=[]
        for stage in ['P12','adult']:
            pos,y=count_matrix(stage,c)
            assert (np.diff(pos)>0).all()
            if not store:store.append(pos)
            np.testing.assert_array_equal(pos,store[0])
            # num_modC plus num_C is coverage in cytosine calls.
            for k in range(2):
                mask=np.array([k,2+k])
                t=y[:,mask,2:].sum(axis=1,dtype='i8')
                n=t[:,0]+t[:,1]
                m=t[:,0]
                name=stage+'_'+str(k+1)
                levels.append(name)
                store.extend([n,m])
                assert m.min()>=0 and (m<=n).all() and n.max()<=2**31-1
                rows.append(dict(chrom=c,reference=len(n),source=name,
                       pools=','.join(samples[samples.stage==stage].sample_id.iloc[mask]),covered=int(np.sum(n>=5)),
                       total=int(n.sum()),modified=int(m.sum())))
        assert levels==ORDER
        f=KEEP/'controls'/(c+'.bin')
        z=np.stack(store).astype('<i4')
        z.tofile(f)
        assert np.array_equal(np.fromfile(f,dtype='<i4').reshape(z.shape),z)
        digest=hash_file(f)
        for r in rows[-4:]:r.update(sha256=digest,bytes=f.stat().st_size)
        print(c,z.shape,digest,flush=True)
    write(pd.DataFrame(rows),TAB/'controls.tsv')


if __name__=='__main__':main()
