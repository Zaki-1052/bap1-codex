# investigations/ring_dna/gu_dyads.py
"""Align Gu et al. individual P21 neuronal EM-seq ratios to orthologous mm10 cerebellar dyads."""
from fetch import *
import numpy as np
from time import monotonic

GU=[f'GSM{i}' for i in GU_IDS[:8]]
EXPECTED=['WT','3a1KO','3a2KO','3a1dN']
RATES=KEEP/'gu'


def md5(f):
    with f.open('rb') as h:return hashlib.file_digest(h,'md5').hexdigest()


def reference():
    source=read(TAB/'mm9_sites.tsv').set_index('chrom')
    align=read(TAB/'reciprocal_lift.tsv').set_index('chr')
    maps={}; counts=[]
    for c in AUTO:
        p=KEEP/f'{c}_mm9.npy'
        q=KEEP/f'{c}_align.tsv.gz'
        assert hash_file(p)==source.loc[c,'digest'] and md5(q)==align.loc[c,'md5']
        coords=np.load(p,allow_pickle=False)
        sites=read(q)
        t=np.fromfile(KEEP/f'{c}_target.bin',dtype='<i4')
        assert len(sites)==align.loc[c,'reciprocal'] and len(t)==align.loc[c,'common']
        assert sites.mm9.is_unique and sites.mm10.is_unique and sites.mm10.is_monotonic_increasing
        i=np.searchsorted(t,sites.mm10)
        assert np.array_equal(t[i],sites.mm10)
        k=np.searchsorted(coords,sites.mm9)
        ok=(k<len(coords))&(coords[np.minimum(k,len(coords)-1)]==sites.mm9)
        idx=np.full(len(coords),-1,dtype='i4')
        idx[k[ok]]=i[ok]
        np.testing.assert_array_equal(t[idx[k[ok]]],sites.mm10.to_numpy()[ok])
        maps[c]=(t,coords,idx)
        counts.append(dict(chrom=c,reference_mm9=len(coords),evoC_common=len(t),reciprocal=len(k),preserved=int(ok.sum()),
                           not_cg=int((~ok).sum()),reverse=int((ok & sites.strand.eq('-')).sum())))
    return maps,pd.DataFrame(counts)


def sample(row,maps):
    f=SITE/row.file
    assert row.gsm in GU and row.assembly=='mm9' and f.stat().st_size==row.size
    assert 'Cortical neuron nuclei' in row.sample and 'postnatal day 21' in row.sample
    assert hash_file(f)==row.sha256
    num=GU.index(row.gsm)
    assert row.title==EXPECTED[num//2]+'_Neuron nuclei_Me_'+str(1+num%2)
    path=RATES/(row.gsm+'.npz')
    info=RATES/(row.gsm+'.json')
    if info.is_file():
        r=json.loads(info.read_text())
        assert r['sha256']==hash_file(path) and r['source']==row.sha256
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
    spec=dict(gsm=row.gsm,title=row.title,source=row.sha256,sha256=hash_file(path),checks=list(checks.values()))
    info.write_text(json.dumps(spec,indent=2)+'\n')
    print('completed',row.gsm,'seconds',round(monotonic()-start,1),'rows',sum(d['total'] for d in checks.values()),flush=True)
    return spec


def main():
    RATES.mkdir(exist_ok=True)
    maps,s=reference()
    write(s,TAB/'gu_alignment.tsv')
    print(s.sum(numeric_only=True),flush=True)
    manifest=read(TAB/'gu_checks.tsv')
    input_rows=manifest[manifest.gsm.isin(GU)]
    assert list(input_rows.gsm)==GU
    results=[sample(row,maps) for row in input_rows.itertuples()]
    qc=pd.DataFrame([r for z in results for r in z['checks']])
    write(qc,TAB/'gu_dyads_by_chr.tsv')
    write(pd.DataFrame([{k:v for k,v in z.items() if k!='checks'} for z in results]),TAB/'gu_cache.tsv')
    joint=[]
    for c in AUTO:
        t=maps[c][0]
        v=np.column_stack([np.load(RATES/f'{g}.npz')[c] for g in GU])
        assert v.shape==(len(t),8)
        p=RATES/(c+'.npz')
        np.savez_compressed(p,pos=t,values=v,samples=GU)
        ok=v.min(axis=1)>=0
        print(c,'in all',ok.sum(),'of',len(t),flush=True)
        for j,gsm in enumerate(GU):
            x=v[:,j]
            joint.append(dict(chrom=c,gsm=gsm,complete=int(ok.sum()),n=len(t),observed=(x>=0).sum(),
                              common_sum=x[ok].sum()/1000,observed_sum=x[x>=0].sum()/1000,sha256=hash_file(p) if not j else ''))
    z=pd.DataFrame(joint)
    write(z,TAB/'gu_joint.tsv')
    t=z.groupby('gsm').sum(numeric_only=True)
    t['mean_observed']=t.observed_sum/t.observed
    t['mean_common']=t.common_sum/t.complete
    print(t.round(4))


if __name__=='__main__':main()
