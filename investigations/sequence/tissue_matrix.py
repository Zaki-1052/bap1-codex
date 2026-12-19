# investigations/sequence/tissue_matrix.py
"""Adapt the verified Gu single-dyad reader to the eight whole-tissue files in the same study."""
from gu_tissue import *
from gu_dyads import reference
from time import monotonic
import json

SITE=fetch.SITE
RATES=KEEP/'gu_cortex'
EXPECTED=FIELDS
GU=['GSM'+str(n) for n in GSM]


def sample(row,maps):
    f=SITE/row.file
    assert row.gsm in GU and row.assembly=='mm9' and f.stat().st_size==row.size
    assert 'Cerebral cortex' in row.sample and 'postnatal day 21' in row.sample
    assert hash_file(f)==row.sha256
    num=GU.index(row.gsm)
    assert row.title==EXPECTED[num//2]+'_Cortex_BS_'+str(1+num%2)
    path=RATES/(row.gsm+'.npz')
    info=RATES/(row.gsm+'.json')
    if info.is_file():
        r=json.loads(info.read_text())
        assert r['sha256']==hash_file(path) and r['source']==row.sha256 and r['source_code']==hash_file(Path(__file__))
        print('verified previous',row.gsm)
        return r
    result={c:np.full(len(maps[c][0]),-1,'i2') for c in AUTO}
    checks={c:dict(gsm=row.gsm,chrom=c,total=0,ref_CG=0,kept=0,source_sum=0,kept_sum=0) for c in AUTO}
    previous={c:-1 for c in AUTO}
    start=monotonic()
    for x in read(f,names=COLUMNS+['value'],header=None,dtype={'chrom':str,'start':'i4','end':'i4','value':float},chunksize=1000000):
        assert x.chrom.notna().all() and x.value.min()>=0 and x.value.max()<=1
        assert (x.end-x.start).eq(1).all()
        assert np.max(np.abs(1000*x.value-np.round(1000*x.value)))<1.e-6
        for chrom,u in x.groupby('chrom'):
            if chrom not in AUTO:continue
            mm10,mm9,reverse=maps[chrom]
            z=u.start.to_numpy()
            assert np.all(np.diff(z)>0) and previous[chrom]<z[0]
            previous[chrom]=z[-1]
            v=u.value.to_numpy()
            j=np.searchsorted(mm9,z)
            ok=(j<len(mm9))&(mm9[np.minimum(j,len(mm9)-1)]==z)
            k=reverse[j[ok]]
            keep=k>=0
            result[chrom][k[keep]]=np.rint(1000*v[ok][keep]).astype('i2')
            d=checks[chrom]
            d['total']+=len(z);d['ref_CG']+=int(ok.sum());d['kept']+=int(keep.sum())
            d['source_sum']+=float(v.sum());d['kept_sum']+=float(v[ok][keep].sum())
    for c,z in result.items():
        d=checks[c]
        assert d['kept']>0 and d['ref_CG']/d['total']>.999, (c,d)
        assert np.sum(z>=0)==d['kept'] and np.isclose(np.sum(z[z>=0])/1000,d['kept_sum'])
    np.savez_compressed(path,**result)
    spec=dict(source_code=hash_file(Path(__file__)),gsm=row.gsm,title=row.title,source=row.sha256,sha256=hash_file(path),checks=list(checks.values()))
    info.write_text(json.dumps(spec,indent=2)+'\n')
    print('completed',row.gsm,'seconds',round(monotonic()-start,1),'rows',sum(d['total'] for d in checks.values()),flush=True)
    return spec



def main():
    RATES.mkdir(exist_ok=True)
    maps,check=reference()
    pd.testing.assert_frame_equal(check,read(fetch.TAB/'gu_alignment.tsv'))
    meta=read(TAB/'gu_cortex_checked.tsv')
    assert list(meta.gsm)==GU
    info=[sample(r,maps) for r in meta.itertuples()]
    t=pd.DataFrame([s for q in info for s in q['checks']])
    print(t.groupby('gsm').sum(numeric_only=True))
    write(t,TAB/'gu_cortex_by_chr.tsv')
    write(pd.DataFrame([{k:v for k,v in row.items() if k!='checks'} for row in info]),TAB/'gu_cortex_grid.tsv')


if __name__=='__main__':main()
