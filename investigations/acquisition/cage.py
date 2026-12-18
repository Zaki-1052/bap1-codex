# investigations/acquisition/cage.py
"""Read robust FANTOM5 peaks via UCSC mm10. Use listed tissue TPM only as positive evidence."""
from annotations_source import DOWN
from tiles import *
import pyBigWig
import re

# The UCSC bigBed sourceScores column is a preformatted table. Parse only plain-text
# fields in named samples, never render or execute the embedded web material.
SCORE=re.compile(r"^>(cerebell(?:um|ar granule cells), [^<]+?)</A></TD><TD [^>]*abbr='(\d+)'>([0-9.]+)</TD>")
LABEL=re.compile(r"^(cerebellum|cerebellar granule cells), (?:embryo |neonate )?(adult|[EN]\d+)(?:, biol_rep(\d+) \(([^)]+)\))?[.](CNhs\d+)[.](.+)$")
DIRECTION=['+','-']


def extract(row):
    start,end,s=row
    label,score,strand,a,b,raw=s.split('\t',5)
    p=int(a)
    assert strand in DIRECTION and p>=start and p<end and p<int(b)<=end,(start,end,a,b,strand)
    levels={}
    begin=0
    while True:
        i=raw.find('>cerebell',begin)
        if i<0:break
        begin=i+1
        m=SCORE.match(raw[i:i+450])
        if not m:
            raise RuntimeError(raw[i:i+120])
        title,ordered,tpm=m.groups()
        value=float(tpm)
        assert title not in levels and value>=0 and abs(value*100-int(ordered))<=1.001,(title,value,ordered)
        levels[title]=value
    return dict(start=start,end=end,label=label,strand=strand,thick_start=p,thick_end=int(b)),levels


def chromosome(db,c):
    path=KEEP/'cage'/(c+'.parquet')
    records=[]
    for k in range(0,LENGTHS[c],3000000):
        rows=db.entries(c,k,min(k+3000000,LENGTHS[c]))
        if rows is None:continue
        for row in rows:
            if row[0]<k:continue
            record,levels=extract(row)
            records.append({**record,**levels})
        del rows
    frame=pd.DataFrame(records)
    assert frame.start.is_monotonic_increasing and not frame.duplicated(['start','end','strand']).any()
    frame.insert(0,'chrom',c)
    h=frame.columns[7:].tolist()
    assert all('cerebell' in st for st in h)
    frame.to_parquet(path,compression='zstd',index=False)
    return frame,h


def main():
    (KEEP/'cage').mkdir(exist_ok=True)
    src=DOWN/'mm10.cage_peak.bb'
    digest=hash_file(src)
    s=read(TAB/'annotations.tsv')
    assert s[s.file.eq(src.name)].sha256.item()==digest
    print('input',digest,flush=True)
    all_rows=[]
    ids=set()
    results=[]
    with pyBigWig.open(str(src)) as db:
        print('format',db.SQL())
        for c in AUTO[::-1]:
            t=monotonic()
            df,h=chromosome(db,c)
            rec=dict(chrom=c,peaks=len(df),columns=len(h),listed=int(df[h].notna().any(axis=1).sum()),
                     hash=hash_file(KEEP/'cage'/(c+'.parquet')))
            print(rec,round(monotonic()-t,1),flush=True)
            all_rows.append(rec)
            ids.update(h)
            results.append(df)
    frame=pd.concat(results,ignore_index=True)
    rec=[]
    for s in sorted(ids):
        m=LABEL.match(s)
        assert m,s
        source,age,rep,abbrev,identifier,key=m.groups()
        group='whole' if source=='cerebellum' else 'granule'
        info=dict(label=s,code=identifier,key=key,group=group,age=age,rep=rep,abbrev=abbrev,
                  detected=int(frame[s].notna().sum()),above1=int(frame[s].ge(1).sum()),
                  above5=int(frame[s].ge(5).sum()))
        rec.append(info)
    info=pd.DataFrame(rec)
    assert info.code.is_unique
    print(info.to_string(index=False))
    assert set(info.age)=={'adult','N30','N09','N06','N03','N00',*[f'E{t}' for t in range(11,19)]}
    hs=info.label.tolist()
    levels=frame[hs]
    frame=frame.drop(columns=hs)
    frame['listed']=levels.notna().any(axis=1)
    frame['positive']=levels.ge(1).any(axis=1)
    for (group,age),idx in info.groupby(['group','age']).indices.items():
        sig=levels.iloc[:,idx]
        frame[f'{group}_{age}_max']=sig.max(axis=1)
        frame[f'{group}_{age}_above1']=sig.ge(1).sum(axis=1).astype('int8')
    frame.to_parquet(KEEP/'cage.parquet',compression='zstd',index=False)
    print('coverage',len(frame),frame.listed.sum(),frame.positive.sum(),hash_file(KEEP/'cage.parquet'))
    write(pd.DataFrame(all_rows),TAB/'cage_files.tsv')
    write(info,TAB/'cage_samples.tsv')


if __name__=='__main__':main()
