# investigations/polycomb/code/conway_verify.py
"""Test the compiled parser and mapper splitting against direct pysam interpretation of real archives."""
from conway_align import *
import pysam

def reference(path,species):
    rows=[]
    labels={k:i+1 for i,k in enumerate(AUTO+['chrX','chrY','chrM'])}
    with pysam.AlignmentFile(str(path),'r') as handle:
        for a in handle:
            b=next(handle)
            if a.is_read2:a,b=b,a
            assert a.is_read1 and b.is_read2 and a.query_name==b.query_name
            if a.is_unmapped:
                assert b.is_unmapped
                rows.append((int(a.query_name),0,0,0,0))
            else:
                assert a.reference_name==b.reference_name and a.is_proper_pair and b.is_proper_pair
                left=min(a.reference_start,b.reference_start)
                width=max(a.reference_end,b.reference_end)-left
                assert abs(a.template_length)==abs(b.template_length)==width
                mark=24 if species=='fly' else labels.get(a.reference_name,23)
                rows.append((int(a.query_name),left,width,mark,int(not a.is_reverse)))
    return np.array(rows,dtype=DT)

def run():
    folder=BASE_DIR/'pilot'
    paths=[folder/f'mate{i}.fq' for i in [1,2]]
    results=[]
    for species in REFS:
        full=reference(folder/f'{species}.sam',species)
        hit=full['ch']>0
        assert hit.sum()>0 and len(full)>hit.sum()
        arr=[]
        for start,num in [(0,2000),(2000,3000)]:
            z=align(paths,folder,species,start,num,1)
            v=np.fromfile(fragment_file(folder,species,start),DT)
            arr.append(v)
        test=np.concatenate(arr)
        np.testing.assert_array_equal(np.sort(full,order='spot'),np.sort(test,order='spot'))
        print(species,'split and whole agree on all fields',len(test),'mapped',hit.sum(),flush=True)
        results.append(dict(species=species,total_pairs=5000,reported=len(full),mapped=hit.sum(),
                 suppressed=(~hit).sum(),unmapped=5000-len(full),matched=len(test),
                 sha=hashlib.sha256(np.sort(test,order='spot').tobytes()).hexdigest()))
    write(pd.DataFrame(results),TAB/'conway_parse_check.tsv')
if __name__=='__main__':run()
