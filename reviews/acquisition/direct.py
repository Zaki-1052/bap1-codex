# reviews/acquisition/direct.py
"""Recount the original 16 Tabix inputs separately from the primary analyzers and spot check the C++ merge."""
from common import *
import sys,json,pysam,subprocess
from time import monotonic

TARGET=W/'retained/acquisition/recount'
READER=TARGET/'reader'
HERE=Path(__file__).resolve().parent
IDS=read(R/'manifests/evoc_samples.tsv')[['stage','sample_id','condition','batch','sex']]
assert IDS.stage.tolist()==['P12']*8+['adult']*8 and IDS.condition.tolist()==(['control']*4+['mutant']*4)*2
DT=np.dtype([('start','<i4'),('sites','<i4'),('rates','<f4',(16,3))])
assert DT.itemsize==200 and sys.byteorder=='little'
FILES=[P/('bigwig/quant_CG' if r.stage=='P12' else 'quant_CG_adult')/(r.sample_id+'.genome.modc_quant.tsv.gz')
       for r in IDS.itertuples()]


def tiny(c,sites):
    # Read a few regions again with pysam, separate from the direct htslib iterator.
    observed=[]
    for path in FILES:
        lookup={}
        with pysam.TabixFile(str(path)) as h:
            assert h.header[0]=='# Chrom Start num_modC num_mC num_hmC num_C num_total strand'
            for loc in sites['start']:
                a=int(loc)
                for item in h.fetch(c[3:],max(0,a-4),a+504):
                    chr0,base,m,meth,hydroxy,u,n,strand=item.split('\t')
                    assert chr0==c[3:] and strand=='.'
                    pos=int(base)-1
                    if not a<=pos<a+500:continue
                    den=int(m)+int(u)
                    if den>0:
                        assert den<=int(n) and pos not in lookup
                        lookup[pos]=100.*np.array([m,meth,hydroxy],float)/den
        observed.append(lookup)
    shared=sorted(set.intersection(*[set(q) for q in observed]))
    assert len(shared)==sites['sites'].sum()
    for a,count,expected in sites:
        block=[p for p in shared if a<=p<a+500]
        assert len(block)==count
        direct=np.stack([np.mean([lookup[p] for p in block],axis=0) for lookup in observed])
        np.testing.assert_allclose(direct,expected,atol=1.e-5)


def compute(c):
    f=TARGET/(c+'.bin')
    marker=TARGET/(c+'.json')
    version=dict(code=hash_file(READER),wrapper=hash_file(Path(__file__)),
           sources=[(q.stat().st_size,q.stat().st_mtime_ns) for q in FILES])
    if marker.exists():
        info=json.loads(marker.read_text())
        assert info['version']==json.loads(json.dumps(version)) and hash_file(f)==info['sha256']
        return info
    cmd=[str(READER),c[3:],str(f),*map(str,FILES)]
    print('run',*cmd,flush=True)
    subprocess.run(cmd,check=True)
    x=np.fromfile(f,DT)
    assert len(x) and (np.diff(x['start'])>0).all() and (x['start']%500==0).all() and x['sites'].min()>0
    i=np.random.default_rng(1347+int(c[3:])).choice(len(x),size=12,replace=False)
    tiny(c,x[np.unique(np.r_[0,i,x['sites'].argmax(),len(x)-1])])
    info=dict(version=version,sha256=hash_file(f),chrom=c,bytes=f.stat().st_size,
              sites=int(x['sites'].sum()),bins=len(x),n5=int((x['sites']>=5).sum()))
    out=marker.with_suffix('.new')
    out.write_text(json.dumps(info,indent=2))
    out.replace(marker)
    return info


def main():
    rows=[]
    for c in AUTO[::-1]:
        t=monotonic()
        d=compute(c)
        rows.append({k:v for k,v in d.items() if k!='version'})
        print(c,d['sites'],d['n5'],'seconds',round(monotonic()-t,1),flush=True)
    a=pd.DataFrame(rows)
    write(a,HERE/'sources.tsv')
    print(a.sum(numeric_only=True),flush=True)


if __name__=='__main__':main()
