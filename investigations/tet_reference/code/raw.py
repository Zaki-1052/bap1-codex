# investigations/tet_reference/code/raw.py
"""Validate centered calls against source sequence and quantify raw sample identity."""
from measure_pc import *
import gzip,pysam,sys
RUNS={'SRR13665299':'tkOx','SRR13665300':'tkBs','SRR13665291':'wtOx','SRR13665297':'wtBs'}

def calls(run):
    events=np.fromfile(K/f'{run}.calls','<u4').reshape(-1,3)
    i=events[:,1]
    return pd.DataFrame({'chr':i%256,'pos':events[:,0],'strand':(i>>8)%2,'y':(i>>9)%2,'first':(i>>10)%2,'offset':i>>16,'read':events[:,2]})

def verify(run,d):
    sample=d[d.read<100000]
    seq={}
    with gzip.open(U/f'{run}.prefix','rt') as f:
        keep=set(sample.read)
        for k in range(100000):
            h,s,sep,q=[next(f).strip() for _ in range(4)]
            assert h.split()[0]==f'@{run}.{k+1}' and sep.startswith('+')
            if k in keep:seq[k]=(s,q)
    seen=set()
    incompatible=0
    with pysam.FastaFile(str(FA)) as f:
        for ev in sample.itertuples():
            s,q=seq[ev.read]
            assert ev.offset>=25 and ev.offset<=49 and ord(q[ev.offset])>=53
            assert (s[ev.offset]=='C')==ev.y
            ref=f.fetch('chr'+str(ev.chr),ev.pos-19,ev.pos+21).upper()
            assert ref[19:21]=='CG'
            if ev.strand:ref=ref.translate(str.maketrans('ACGT','TGCA'))[::-1]
            read=s[ev.offset-19:ev.offset+21]
            assert ref.replace('C','T')==read.replace('C','T')
            incompatible+=any(x=='T' and y=='C' for x,y in zip(ref,read))
            key=(ev.chr,ev.pos,ev.strand,ev.offset)
            assert (key not in seen)==ev.first
            seen.add(key)
    print(run,'first 100k reads verified',len(sample),'incompatible C over T',incompatible)

def assess(run):
    label=RUNS[run]
    d=calls(run)
    verify(run,d)
    print(run,len(d),d.read.nunique(),d['first'].sum())
    frames=[]
    for ch,z in d.groupby('chr'):
        with np.load(K/f'chr{ch}.npz') as f:
            p=f['p']
            raw=f['raw']
        ids=np.searchsorted(p,z.pos)
        assert (p[ids]==z.pos).all()
        for strand,sign in [(z.strand,'same'),(1-z.strand,'opp')]:
            for k,name in enumerate(STAGES):
                m,h=raw[ids,strand,k,:].T
                z[name+sign+'m']=m
                z[name+sign+'s']=m+h
        frames.append(z)
    d=pd.concat(frames)
    d['block']=d.read//500000
    d.to_parquet(K/f'{label}.parquet',index=False)
    meta=[]
    for tag,z in [('all',d),('first',d[d['first']==1])]:
        for by in ['block','offset','strand','chr']:
            tab=z.groupby(by).agg(n=('y','size'),rate=('y','mean'),unique=('first','mean'),tk_s=('tksames','mean'),wt_s=('wtsames','mean'),tk_m=('tksamem','mean'),wt_m=('wtsamem','mean'))
            meta.append(tab.rename_axis('bin').reset_index().assign(by=by,subset=tag))
    write(pd.concat(meta),O/f'{label}_qc.tsv')
    rows=[]
    z=d[d['first']==1]
    for a in STAGES:
        for mark in ['m','s']:
            pair=z[['y',a+'same'+mark,a+'opp'+mark]].dropna()
            for j,s in enumerate(['same','opp']):
                x=pair.iloc[:,j+1]
                rows.append(dict(run=run,assay=label,ref=a,mark=mark,strand=s,n=len(pair),raw_mean=pair.y.mean(),ref_mean=x.mean(),rho=x.corr(pair.y),mad=(x-pair.y).abs().mean()))
    table=pd.DataFrame(rows)
    print(table.round(3).to_string(index=False))
    write(table,O/f'{label}_match.tsv')

if __name__=='__main__':
    for run in sys.argv[1:]:assess(run)
