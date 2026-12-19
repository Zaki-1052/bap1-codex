# investigations/sequence/gu_validate.py
"""Verify the two independent exports and control calls from their original ENA sequences."""
from gu_call import *
from stream import DEST
from grid import pref
import gzip

def reference():
    seq={s.splitlines()[0]:''.join(s.splitlines()[1:]).upper() for s in REF.read_text().split('>')[1:]}
    return {(name,k):pref.rc(value) if k else value for name,value in seq.items() for k in range(2)}


def direct(a,path,run):
    refs=reference()
    obs=[]
    limit=int(a.spot.max())
    last=min(limit,750000)
    remaining=set(a.loc[a.spot<=last,'spot'])
    with gzip.open(path[0],'rt') as h1,gzip.open(path[1],'rt') as h2:
        for j in range(1,last+1):
            hd=h1.readline().strip().split(' ')[0]
            x=h1.readline().strip()
            h1.readline()
            q=h1.readline().strip()
            hd2=h2.readline().strip().split(' ')[0]
            y=h2.readline().strip()
            h2.readline()
            v=h2.readline().strip()
            assert hd==hd2=='@'+run+'.'+str(j)
            if j not in remaining:continue
            remaining.remove(j)
            subset=a[a.spot==j]
            r=subset.iloc[0]
            ref=refs[r['name'],int(r.reverse)]
            n=len(ref)
            fragment=(ref+ref)[int(r.start):int(r.start+r.length)]
            for mate,observed,qualities in [(1,x,q),(2,y,v)]:
                template=fragment[:151] if mate==1 else pref.rc(fragment[-151:])
                for cycle,original in enumerate(template):
                    offset=cycle if mate==1 else len(fragment)-1-cycle
                    one,two=('C','T') if mate==1 else ('G','A')
                    if original!=one or observed[cycle] not in (one,two):continue
                    hit=1 if observed[cycle]==one else 0
                    locus=int((r.start+offset)%n)
                    cg=ref[(locus+1)%n]=='G'
                    base=n-1-locus if r.reverse else locus
                    obs.append([j,mate,cycle,offset,base,int(cg),hit,ord(qualities[cycle])-33])
    assert not remaining
    cols=['spot','mate','cycle','offset','pos0','cg','retained','phred']
    np.testing.assert_array_equal(np.array(obs),a.loc[a.spot<=last,cols].to_numpy())
    return len(obs)


def compare(r):
    prefix=DEST/(r.run+'_prefix')
    params=json.loads((prefix/'complete.json').read_text())
    pilot=HOME/(r.run+'_calls.parquet')
    details=json.loads(pilot.with_suffix('.json').read_text())
    assert params['label']['start']==1 and params['label']['end']==N and details['key']['pairs']==N
    assert hash_file(prefix/'calls.parquet')==params['products']['calls.parquet']
    assert hash_file(pilot)==details['sha256']
    a=pd.read_parquet(pilot,use_threads=False)
    b=pd.read_parquet(prefix/'calls.parquet',use_threads=False)
    paths=inputs(r)
    checked=direct(a,paths,r.run)
    # These rows can differ in qualities after accession-level SRA packing. Compare
    # base calls and Q20 inclusion explicitly in addition to exact read identities.
    match=[]
    with gzip.open(paths[0],'rt') as h1,gzip.open(paths[1],'rt') as h2:
        for line in (prefix/'raw.probe').read_text().splitlines():
            i,seq,q=line.split('\t')
            records=[]
            for h in [h1,h2]:
                parts=[h.readline().strip() for _ in range(4)]
                assert parts[0].split()[0]=='@'+r.run+'.'+i
                records.append(parts)
            match.append([records[0][j]+records[1][j]==target for j,target in [(1,seq),(3,q)]])
    assert len(match)==1024 and np.all(np.array(match)[:,0])
    pd.testing.assert_frame_equal(a.drop(columns='phred'),b.drop(columns='phred'))
    return dict(run=r.run,ena_sha256=hash_file(pilot),sra_sha256=hash_file(prefix/'calls.parquet'),
                input_matching_sequences=sum(m[0] for m in match),input_matching_qualities=sum(m[1] for m in match),
                n_probe=len(match),paired=a.spot.nunique(),matching_calls=len(a),q_equal=(a.phred==b.phred).sum(),
                q20_equal=((a.phred>=20)==(b.phred>=20)).sum(),python_direct=checked)


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--run',nargs='+',default=['SRR16892995','SRR13360092'])
    config=arg.parse_args()
    v=roster()
    results=[]
    for r in v[(v.mate==1)&v.run.isin(config.run)].itertuples():
        results.append(compare(r))
        print(results[-1],flush=True)
    assert len(results)==len(config.run)
    write(pd.DataFrame(results),TAB/f'control_check_{len(results)}.tsv')
