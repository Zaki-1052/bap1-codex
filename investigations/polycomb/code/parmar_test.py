# investigations/polycomb/code/parmar_test.py
"""Check inclusive SRA ranges, mate order and duplicate boundaries across two short slices."""
from parmar_align import *
from tempfile import TemporaryDirectory

def test():
    r=next(read(ROW).itertuples(index=False))
    source=resolve(r)[1]
    with TemporaryDirectory(dir=WORKING) as tmp:
        path=Path(tmp)
        def get(start,end):
            files=spot_reads(r,path,source,start,end)
            contents=[f.read_bytes().splitlines() for f in files]
            for k,lines in enumerate(contents,1):
                assert len(lines)==4*(end-start+1)
                assert all(lines[4*j]==f'@{r.accession}.sra.{j+start}/{k}'.encode() for j in range(end-start+1))
                for j in range(end-start+1):
                    assert len(lines[4*j+1])==len(lines[4*j+3])==101
            return contents
        a=get(CHUNK_SIZE-3,CHUNK_SIZE+2)
        b=get(CHUNK_SIZE+1,CHUNK_SIZE+5)
        assert all(x[-8:]==y[:8] for x,y in zip(a,b))
        print('overlap agrees')
if __name__=='__main__':test()
