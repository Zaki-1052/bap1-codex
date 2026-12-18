# investigations/acquisition/external_grid.py
"""Check each He et al. Bismark record and retain counts only at reciprocal common mm10 CpG dyads."""
from external_source import DIR
from tiles import *
import json
sys.path.insert(0,str(R/'investigations/ring_dna'))
from gu_dyads import reference

STORE=KEEP/'tab'
FIELDS=['chrom','s','e','percent','m','u']


def parse(row,ref):
    file=DIR/row.file
    assert row.assembly=='mm9' and row.bytes==file.stat().st_size and hash_file(file)==row.sha256
    out=STORE/(row.gsm+'.npz')
    info=out.with_suffix('.json')
    checksum=hash_file(Path(__file__))
    if info.exists():
        rec=json.loads(info.read_text())
        assert rec['code']==checksum and rec['source']==row.sha256 and rec['sha256']==hash_file(out)
        return rec
    maps={c:np.zeros((len(ref[c][0]),2),dtype='i4') for c in AUTO}
    checks={c:dict(chrom=c,gsm=row.gsm,records=0,coverage=0,ref_cg=0,ref_depth=0,plus=0,
          included=0,kept_m=0,kept_n=0,one_off_left=0,one_off_right=0,off_single=0) for c in AUTO}
    last={c:-1 for c in AUTO}
    rows=0
    for d in read(file,header=None,names=FIELDS,chunksize=650000,
                  dtype={k:'i4' for k in ['s','e','m','u']}):
        rows+=len(d)
        assert d.s.eq(d.e).all() and d.s.min()>=1 and min(d.m.min(),d.u.min())>=0
        assert (d.m+d.u).min()>0
        np.testing.assert_allclose(100*d.m.to_numpy(float)/(d.m+d.u),d.percent,rtol=1.e-9,atol=1.e-7)
        for c,x in d.groupby('chrom',sort=False):
            if c not in ref:continue
            allsites,mm9,idx=ref[c]
            s=x.s.to_numpy()
            assert np.all(np.diff(s)>0) and min(s)>last[c]
            last[c]=s[-1]
            z=x.m.to_numpy()
            n=z+x.u.to_numpy()
            counts=checks[c]
            # For Bismark cov, a C in zero-based reference position j contributes a record
            # at j+1 on the forward strand or j+2 on the complementary strand.
            j=mm9.searchsorted(s,side='left')-1
            off=s-mm9[j]
            valid=(j>=0)&((off==1)|(off==2))
            def in_dyad(q):
                i=mm9.searchsorted(q)-1
                return int(np.sum((i>=0)&(q-mm9[i]<=2)))
            counts['one_off_left']+=in_dyad(s-1)
            counts['one_off_right']+=in_dyad(s+1)
            counts['records']+=len(s)
            counts['coverage']+=int(n.sum())
            counts['ref_cg']+=int(valid.sum())
            counts['ref_depth']+=int(n[valid].sum())
            counts['plus']+=int(np.sum(valid&(off==1)))
            counts['off_single']+=int(np.sum((~valid)&(n==1)))
            keep=valid&(idx[j]>=0)
            k=idx[j[keep]]
            np.add.at(maps[c][:,0],k,z[keep])
            np.add.at(maps[c][:,1],k,n[keep])
            counts['included']+=len(k)
            counts['kept_m']+=int(z[keep].sum())
            counts['kept_n']+=int(n[keep].sum())
    for c,t in maps.items():
        a=checks[c]
        assert np.all((t[:,0]>=0)&(t[:,0]<=t[:,1]))
        assert t[:,0].sum()==a['kept_m'] and t[:,1].sum()==a['kept_n']
        assert a['records']>0 and a['ref_cg']/a['records']>.95,(c,a)
        assert a['ref_cg']>1.4*max(a['one_off_left'],a['one_off_right'])
        a['dyads']=int(np.count_nonzero(t[:,1]))
        a['max_depth']=int(t[:,1].max())
    total=pd.DataFrame(checks.values()).sum(numeric_only=True)
    print(row.gsm,'rows',rows,'reference rate',total.ref_cg/total.records,'depth retained',total.ref_depth/total.coverage,
          'singletons among omitted',total.off_single/(total.records-total.ref_cg),'weighted mean',total.kept_m/total.kept_n,
          'max depth',max(t['max_depth'] for t in checks.values()),flush=True)
    np.savez_compressed(out,**maps)
    with np.load(out) as z:
        for c in AUTO:np.testing.assert_array_equal(maps[c],z[c])
    rec=dict(gsm=row.gsm,code=checksum,source=row.sha256,sha256=hash_file(out),bytes=out.stat().st_size,
             n_rows=rows,checks=list(checks.values()))
    temp=info.with_suffix('.new')
    temp.write_text(json.dumps(rec,indent=2))
    temp.replace(info)
    return rec


def main():
    STORE.mkdir(exist_ok=True)
    ref,totals=reference()
    orig=read(R/'investigations/ring_dna/results/gu_alignment.tsv')
    pd.testing.assert_frame_equal(totals,orig)
    print('mm9 reciprocal',totals.preserved.sum(),flush=True)
    t=read(TAB/'TAB_files.tsv')
    rows=[]
    for r in t.itertuples():
        start=monotonic()
        rows.append(parse(r,ref))
        print(r.title,'seconds',round(monotonic()-start,2),flush=True)
    summary=pd.DataFrame([s for run in rows for s in run['checks']])
    write(summary,TAB/'TAB_by_chr.tsv')
    files=pd.DataFrame([{k:v for k,v in row.items() if k!='checks'} for row in rows])
    write(files,TAB/'TAB_grid.tsv')
    print(summary.groupby('gsm').sum(numeric_only=True).to_string(),flush=True)


if __name__=='__main__':main()
