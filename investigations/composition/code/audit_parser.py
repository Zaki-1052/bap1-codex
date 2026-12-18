# investigations/composition/code/audit_parser.py
"""Compare the compact C++ parser with Arrow's gzip TSV reader on one cell per subclass."""
from atlas_metadata import *
import pyarrow.csv as csv
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import json
import pysam

def validate(row,reference):
    src=SCRATCH/(row.acc+".tsv.gz")
    source=LARGE/(row.acc+".parquet")
    audit=json.loads((LARGE/(row.acc+".json")).read_text())
    assert hash_file(src)==audit['source_sha'] and hash_file(source)==audit['product_sha']
    names=['name','start','strand','word','m','n','unused']
    fields=dict(zip(names,[pa.string(),pa.int64(),pa.string(),pa.string(),pa.int32(),pa.int32(),pa.string()]))
    reader=csv.open_csv(src,read_options=csv.ReadOptions(column_names=names,block_size=32*1024*1024),
                    parse_options=csv.ParseOptions(delimiter='\t'),convert_options=csv.ConvertOptions(column_types=fields))
    st=pq.read_table(source).to_pandas()
    total=0
    i=0
    stats=np.zeros((19,4,4),np.int64)
    for t in reader:
        total+=t.num_rows
        sample=t.filter(pc.and_(pc.is_in(t['name'],value_set=pa.array(AUTO)),
                           pc.match_substring_regex(t['word'],pattern="^CG.|^CAC$"))).to_pandas()
        j=i+len(sample)
        check=st.iloc[i:j]
        assert np.array_equal(check.ch, sample.name.map({ch:k+1 for k,ch in enumerate(AUTO)}))
        assert np.array_equal(check.pos+1,sample.start)
        assert sample.strand.isin(["+","-"]).all()
        labels=sample.word.eq("CAC").astype(int)+2*sample.strand.eq("-").astype(int)
        assert np.array_equal(check.ctx,labels)
        assert np.array_equal(check.met,sample.m) and np.array_equal(check['cov'],sample.n)
        for (ch,k),g in check.groupby(["ch","ctx"]):
            # Every 103rd retained position, including the first of each class in each block.
            # These checks use the opposite strand's genomic word where appropriate.
            subset=g.pos.to_numpy(dtype=int)[::103]
            bases=(b"CG",b"CAC",b"CG",b"GTG")[k]
            ix=subset-(len(bases)-1 if k>=2 else 0)
            seq=reference[ch-1]
            assert np.min(ix)>=0 and np.max(ix)+len(bases)<=len(seq)
            ok=np.logical_and.reduce([seq[ix+h]==base for h,base in enumerate(bases)])
            stats[ch-1,k]+=[len(g),len(ok),int(sum(ok)),int(g['cov'].sum())]
        i=j
    assert total==audit["rows"] and i==len(st)
    assert (stats[:,:,1]>0).all() and (stats[:,:,1]==stats[:,:,2]).all(), (row.acc,stats)
    print(row.acc,row.category,"all",total,"cg_cac",i,"exact_reference",stats[:,:,2].sum(),flush=True)
    return [dict(acc=row.acc,category=row.category,chrom=AUTO[c],ctx=k,rows=cnt,checked=n,matched=match,reads=cov)
                for c,chrom in enumerate(stats) for k,(cnt,n,match,cov) in enumerate(chrom)]

def main():
    refs=read(TAB/"reference_manifest.tsv").query("within_type==0")
    assert refs.category.nunique()==len(refs)==12
    with pysam.FastaFile(str(FA)) as db:
        seq=[np.frombuffer(db.fetch(c).upper().encode(),dtype=np.uint8) for c in AUTO]
    results=[]
    for row in refs.itertuples():
        results.extend(validate(row,seq))
    out=pd.DataFrame(results)
    write(out,TAB/"parser_audit.tsv")
    print(out.groupby("ctx")[["rows","checked","matched","reads"]].sum().to_string())
if __name__=="__main__":main()
