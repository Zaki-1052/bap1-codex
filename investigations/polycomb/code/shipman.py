# investigations/polycomb/code/shipman.py
"""Public chemical negative comparator in non-neuronal material with MS-verified K36 depletion.

Analyse each GEO CPM track independently before joining across assays by condition.
"""
from helpers import *
import json, argparse, re, shutil, requests, subprocess, pyBigWig
from datetime import datetime,timezone

PUBLIC=RET/'assay_controls'
SOURCE=RET/'specificity'
CACHE=SCRATCH/'public_ms'
CACHE.mkdir(exist_ok=True)
WIDTH=10000
GROUPS=['QuiKO','QKO','Parental']
FULL=['H3K36me3','H3K27me3','H3K36me2','H3K9me3']

def table():
    ms=pd.read_excel(one(PUBLIC,'*MOESM6*'),header=2)
    rx=pd.read_excel(one(PUBLIC,'*MOESM4*'),header=2)
    assert ms.columns.to_list()==rx.columns.to_list()==['Sample','H3K36me1','H3K36me2','H3K36me3']
    both=ms.merge(rx,on='Sample',suffixes=['_MS','_Rx'],validate='one_to_one')
    ab=pd.read_excel(one(PUBLIC,'*MOESM3*'),header=1)
    assert ab[ab.Antibody.str.contains('H3K36me3')].Identifier.item()=='RRID:AB_2615073, Cat # 61101'
    rows=[]
    for key in [243566,274367]:
        txt=SOURCE/f'GSE{key}_gsm.txt'
        for entry in txt.read_text().split('^SAMPLE = ')[1:]:
            lines=entry.splitlines()
            tag=lines[0]
            title=lines[1].split(' = ')[1]
            if key==243566:
                expr=r'^C3H10T1-2_(Parental|NSD123_SETD2_QKO|NSD123_SETD2_ASH1L_QuiKO)_(H3K36me[23])_rep([123])$'
            else:
                expr=r'^C3H10T1-2_(Parental|NSD1-2-3-SETD2-QKO|NSD1-2-3-SETD2-ASH1L-QuiKO)_CUTandRUN(?:_c1)?_(H3K(?:27|9)me3)_rep([12])$'
            match=re.match(expr,title)
            if not match:continue
            condition=match[1].split('_')[-1].split('-')[-1]
            mark,rep=match[2],int(match[3])
            assert condition in GROUPS and 'Assembly: mm10' in entry
            reagent=next(s.split('antibody: ')[1] for s in lines if s.startswith('!Sample_characteristics_ch1') and 'antibody: ' in s)
            assert mark in reagent
            if mark=='H3K36me3':assert reagent=='H3K36me3 (Active Motif, 61101)'
            if mark=='H3K36me2':assert reagent=='H3K36me2 (Cell Signaling, 2901)'
            urls=[s.split(' = ')[1] for s in lines if s.startswith('!Sample_supplementary_file') and s.endswith('.cpm.bw')]
            assert len(urls)==1 and tag in urls[0]
            url=urls[0].replace('ftp://','https://')
            link=f'C3H10T1-2_{match[1]}_rep{rep}' if key==243566 else ''
            rows.append([tag,title,condition,mark,rep,reagent,key,url,link])
    meta=pd.DataFrame(rows,columns=['gsm','title','condition','mark','rep','reagent','series','url','Sample'])
    assert len(meta)==30 and meta.gsm.is_unique
    assert not meta.duplicated(['condition','mark','rep']).any()
    merged=meta.merge(both,how='left',on='Sample',validate='many_to_one')
    assert merged['H3K36me3_MS'].notna().eq(merged['series'].eq(243566)).all()
    print(merged[merged.mark.eq('H3K36me3')][['gsm','Sample','H3K36me3_MS','H3K36me3_Rx']].to_string(index=False))
    write(merged,TAB/'shipman_sources.tsv')
    return merged

def aggregate(f,c,beg,end):
    # Preserve only full bins, including explicitly encoded zero signal.
    bins=np.arange(beg,end,WIDTH)
    record=f.intervals(c,int(beg),int(end))
    if record is None:return np.full(len(bins),np.nan,dtype='float32')
    r=np.asarray(record,dtype=float)
    l=r[:,0].astype('int64');h=r[:,1].astype('int64')
    l[0]=max(l[0],beg);h[-1]=min(h[-1],end)
    v=r[:,2]
    assert np.isfinite(v).all() and (v>=0).all() and (h>l).all() and (h[:-1]<=l[1:]).all()
    edges=np.r_[bins,end]
    # Integral through complete intervals plus part of the next interval when present.
    ix=np.searchsorted(h,edges,'right')
    next_i=np.minimum(ix,len(h)-1)
    extra=np.clip(edges-l[next_i],0,h[next_i]-l[next_i])
    extra[ix==len(h)]=0
    span=np.r_[0,np.cumsum(h-l)][ix]+extra
    mass=np.r_[0.,np.cumsum((h-l)*v,dtype=float)][ix]+extra*v[next_i]
    out=np.diff(mass)/WIDTH
    assert out.min()>-1e-8 and np.diff(span).max()<=WIDTH
    out[np.diff(span)<WIDTH]=np.nan
    return np.maximum(0,out).astype('float32')

def fetch_one(r):
    dst=PUBLIC/(r.gsm+'.npz')
    proof=PUBLIC/(r.gsm+'.json')
    cache=CACHE/(r.gsm+'.bw')
    if proof.exists():
        prev=json.loads(proof.read_text())
        assert prev['url']==r.url and prev['saved_sha']==hash_file(dst)
        return prev
    if shutil.disk_usage(CACHE).free<70*1024**3:raise RuntimeError('disk space')
    print(datetime.now(timezone.utc).isoformat(),'new',r.gsm,r.url,flush=True)
    x=requests.head(r.url,allow_redirects=True,timeout=(20,60))
    x.raise_for_status()
    size=int(x.headers['Content-Length'])
    assert size>1000000
    if not cache.exists() or cache.stat().st_size<size:
        cmd=['curl','--fail','--silent','--show-error','--max-time','900','--location','--connect-timeout','20','--retry','3','--continue-at','-','--output',str(cache),r.url]
        print(*cmd)
        subprocess.run(cmd,check=True)
    assert cache.stat().st_size==size
    digest=hash_file(cache)
    rng=np.random.default_rng(147288)
    data={};diff=[]
    with pyBigWig.open(str(cache)) as f:
        print(f.header())
        for chrom in AUTO:
            assert f.chroms(chrom)==LENGTHS[chrom]
            n=LENGTHS[chrom]//WIDTH*WIDTH
            z=np.concatenate([aggregate(f,chrom,a,min(a+5000000,n)) for a in range(0,n,5000000)])
            assert len(z)==n//WIDTH
            data[chrom]=z
            valid=np.flatnonzero(np.isfinite(z))
            assert len(valid)>len(z)*.6
            for j in rng.choice(valid,5,replace=False):
                a=int(j*WIDTH)
                exact=f.stats(chrom,a,a+WIDTH,exact=True,type='mean')[0]
                assert exact is not None and np.isclose(z[j],exact,atol=1e-7,rtol=1e-6)
                diff.append(abs(float(z[j])-exact))
    pooled=np.concatenate(list(data.values()))
    np.savez_compressed(dst,**data)
    outcome=dict(gsm=r.gsm,url=r.url,bytes=size,sha256=digest,n=len(pooled),tested=int(np.isfinite(pooled).sum()),
                 median=float(np.nanmedian(pooled)),q99=float(np.nanquantile(pooled,.99)),direct_checks=len(diff),
                 error=max(diff),saved_sha=hash_file(dst))
    proof.write_text(json.dumps(outcome,indent=2))
    print(datetime.now(timezone.utc).isoformat(),'complete',outcome,flush=True)
    cache.unlink()
    return outcome

def run(phase):
    meta=table()
    if phase=='inventory':return
    work=[]
    for condition in GROUPS:
        for mark in FULL:
            for row in meta[(meta.condition==condition)&(meta.mark==mark)].itertuples(index=False):
                work.append(row)
    if phase=='pilot':work=work[:1]
    elif phase!='all':work=[row for row in work if row.condition==phase]
    assert len(work)>0
    print(pyBigWig.__version__,len(work))
    out=[fetch_one(r) for r in work]
    write(pd.DataFrame(out),TAB/f'shipman_{phase}_tracks.tsv')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('phase',choices=['inventory','pilot','all']+GROUPS)
    run(p.parse_args().phase)
