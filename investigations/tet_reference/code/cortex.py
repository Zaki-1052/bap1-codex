# investigations/tet_reference/code/cortex.py
"""Map complete MM285 probes to common mm10 dyads and lab measurements."""
from measure_pc import *
import re
def read_betas():
    soft=(U/'GSE271375_samples.soft').read_text()
    titles=re.findall('!Sample_title = Tet1, Cortex, (.*), (.*) Rep([1-8])',soft)
    print(titles)
    cols={}
    for sample in pd.read_csv(U/'tet1.csv.gz',dtype={'Betas':'f4'},chunksize=296070):
        assert sample.Sample.nunique()==1 and len(sample)==296070
        name=sample.Sample.iat[0]
        assert name not in cols and sample.ProbeID.is_unique
        cols[name]=sample.set_index('ProbeID').Betas
    labels=sorted(cols)
    assert len(titles)==len(labels)==48
    assert {f'{y}{n}_{x}'.lower() for x,y,n in titles}=={s.lower() for s in labels}
    a=pd.DataFrame(cols)
    assert len(a)==296070
    assert a.min().min()>=0 and a.max().max()<=1
    print(a.describe().T)
    m=read(U/'manifest.tsv.gz',usecols=['CpG_chrm','CpG_beg','CpG_end','Probe_ID','target','mapQ_A','mapQ_B','type']).rename(columns={'CpG_chrm':'chrom','CpG_beg':'start','CpG_end':'end'})
    print('manifest',len(m),'no exact match',len(a.index.difference(m.Probe_ID)))
    x=m.merge(a,left_on='Probe_ID',right_index=True,validate='one_to_one')
    for mask in [x.target.eq('CG')&x.chrom.isin(AUTO),x.mapQ_A.ge(30)&(x.type.eq('II')|x.mapQ_B.ge(30)),~x.duplicated(['chrom','start'],keep=False),x[labels].notna().all(axis=1)]:
        x=x[mask.loc[x.index]].copy()
        print('remaining probes',len(x))
    assert (x.end-x.start==2).all()
    x.start=x.start.astype(int)
    x.end=x.end.astype(int)
    for b in blacklists().values(): x=x[~overlap_mask(x,b)]
    print('after masks',len(x))
    x.to_parquet(K/'mm285_filtered.parquet',index=False)

def map_probes():
    x=pd.read_parquet(K/'mm285_filtered.parquet')
    pages=[]
    for chrom in AUTO:
        y=x.loc[x.chrom==chrom].sort_values('start').copy()
        with np.load(C/f'{chrom}.npz') as f:
            p=f['pos']; ids=np.searchsorted(p,y.start)
            valid=(ids<len(p)) & (p[ids.clip(max=len(p)-1)]==y.start.values)
            print(chrom,len(y),sum(~valid))
            assert valid.mean()>.99
            ev=f['rates'][ids[valid]]
        y=y.loc[valid]
        for k in range(16):
            for j,m in enumerate(MET):
                y[f'lib{k}_{m}']=ev[:,k,j].astype('f4')/1000
        pages.append(y[(ev[:,:,0]>=0).all(1)])
    d=pd.concat(pages,ignore_index=True)
    print('reference and complete lab',len(d))
    d.to_parquet(K/'mm285.parquet',index=False)

if __name__=='__main__':
    read_betas()
    map_probes()
