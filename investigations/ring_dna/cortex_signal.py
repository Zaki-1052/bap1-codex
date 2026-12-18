# investigations/ring_dna/cortex_signal.py
"""Measure native-assembly Gu and Li ChIP-seq at corresponding summit bases."""
from fetch import *
import pyBigWig
import time

MAPPED=R/'investigations/development/results/mm9_coordinates.tsv.gz'
DEST=KEEP/'chromatin'
LABEL={'GSM5683973':'P21_DNMT3A','GSM5683974':'P21_DNMT3A_dN','GSM5005395':'P18_IN','GSM5005396':'P18_FLAG',
       'GSM5683978':'P21_Neu_U','GSM5683977':'P21_Neu_me3','GSM5683976':'P21_Neu_k4','GSM5683975':'P21_Neu_IN',
       'GSM4209246':'P39_me3_WT1','GSM4209247':'P39_me3_WT2','GSM4209248':'P39_me3_KO1','GSM4209249':'P39_me3_KO2'}


def inputs():
    x=read(TAB/'anchors.tsv.gz')[['panel','row','chrom','center']]
    m=read(MAPPED).rename(columns={'assay':'panel'})
    y=x.merge(m,on=list(x),how='left',validate='1:1')
    assert len(y)==len(x) and y.strand.eq('+').all()
    y['mm9_valid']=y.ok2k.eq(True)&y.chrom.eq(y.mm9_chrom)
    print('valid mm9',y.groupby('panel').mm9_valid.agg(['sum','size']))
    hashes=pd.concat([read(TAB/(s+'_checks.tsv')) for s in ['gu','li']],ignore_index=True)
    files=hashes[hashes.file.str.endswith('.bw')]
    assert set(files.gsm)==set(LABEL) and len(files)==len(LABEL)
    return y,files


def measure(d,r):
    source=SITE/r.file
    assert hash_file(source)==r.sha256
    tag=LABEL[r.gsm]
    out=DEST/f'{tag}.npy'
    rec=DEST/f'{tag}.json'
    if rec.is_file():
        meta=json.loads(rec.read_text())
        assert meta['source']==r.sha256 and meta['sha256']==hash_file(out)
        assert meta['code']==hash_file(Path(__file__)) and meta['base']==hash_file(TAB/'anchors.tsv.gz')
        return np.load(out),meta
    sizes=(LENGTHS if r.assembly=='mm10' else read(TAB/'mm9_sites.tsv').set_index('chrom')['length'].to_dict())
    pos=d.center if r.assembly=='mm10' else d.mm9_center
    valid=d.center.notna() if r.assembly=='mm10' else d.mm9_valid
    at=np.full((len(d),3),np.nan)
    checks=0
    start=time.monotonic()
    with pyBigWig.open(str(source)) as bw:
        for c,t in d[valid].groupby('chrom'):
            assert bw.chroms(c)==sizes[c],(r.gsm,c,bw.chroms(c),sizes.get(c))
            locs=pos.loc[t.index].sort_values().astype(int)
            check=set(locs.index[::300].tolist())
            for i,k in locs.items():
                assert 1000<=k<sizes[c]-1000
                z=bw.values(c,k-1000,k+1001,numpy=True)
                assert len(z)==2001
                if not np.isfinite(z).all():continue
                if z.min()<0:raise ValueError((r.gsm,'negative signal'))
                for j,h in enumerate((200,500,1000)):
                    at[i,j]=z[1000-h:1001+h].mean(dtype='f8')
                    if i in check:
                        value=bw.stats(c,k-h,k+h+1,type='mean',exact=True)[0]
                        assert np.isclose(at[i,j],value,rtol=1.e-6,atol=1.e-6)
                        checks+=1
    ok=np.isfinite(at).all(axis=1)
    assert np.all(np.isfinite(at).any(axis=1)==ok) and np.sum(ok)>.9*len(d)
    np.save(out,at)
    meta=dict(gsm=r.gsm,label=tag,assembly=r.assembly,source=r.sha256,sha256=hash_file(out),
              code=hash_file(Path(__file__)),base=hash_file(TAB/'anchors.tsv.gz'),valid=int(valid.sum()),
              measured=int(ok.sum()),checks=checks)
    rec.write_text(json.dumps(meta,indent=2))
    print(r.gsm,tag,ok.sum(),checks,round(time.monotonic()-start,2),flush=True)
    return at,meta


if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    d,files=inputs()
    stats=[]
    maps={}
    for row in files.itertuples():
        vals,item=measure(d,row)
        stats.append(item)
        for j,k in enumerate(['core','near','broad']):maps[item['label']+'_'+k]=vals[:,j]
    out=pd.concat([d,pd.DataFrame(maps)],axis=1)
    write(out,TAB/'external_signal.tsv.gz',float_format='%.9g')
    write(pd.DataFrame(stats),TAB/'external_signal_qc.tsv')
    print(out.groupby('panel').size())
