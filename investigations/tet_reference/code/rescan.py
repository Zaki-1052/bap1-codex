# investigations/tet_reference/code/rescan.py
"""Full TKO sensitivity after genotype-specific early Q20 allele imbalance."""
from public_sra import TMP
from spike import definitions
from grid import *
import sys
def pack(run):
    base=TMP/(run+'.quality')
    output=K/'unfiltered'/run
    output.mkdir(exist_ok=True,parents=True)
    rows=[]
    for chrom in AUTO:
        x=np.fromfile(base/(chrom+'.ev'),dtype='<u8')
        with np.load(C/f'{chrom}.npz') as src:p=src['pos']
        pos=(x>>32).astype('i4')
        i=np.searchsorted(p,pos)
        assert np.array_equal(p[i],pos)
        st=((x>>31)&1).astype('i4')
        mate=((x>>30)&1).astype('i4')
        index=2*(2*i+st)+((x>>10)&1).astype('i4')
        span=(x>>15)&1023
        block=((x>>11)&15).astype('i4')
        quality=x&1023
        assert quality.max()<94
        pair=span>0
        key=pd.Series(x>>15)
        tabs={}
        with np.load(K/'full'/run/f'{chrom}.npz') as ref:
            for sample,flag in [('all',pair),('q20',pair&(quality>=20)),('late',pair&(block>=4)),('late_q20',pair&(quality>=20)&(block>=4))]:
                first=flag.copy()
                first[flag]=~key[flag].duplicated()
                for k in [0,1]:
                    tag='r'+str(k+1)
                    m=first&(mate==k)
                    n=np.bincount(index[m],minlength=4*len(p)).reshape(-1,2)
                    assert n.max()<65535 and n.sum()==m.sum()
                    if sample=='q20':
                        assert np.array_equal(ref[tag],n),(chrom,tag)
                    else:tabs[tag+'_'+sample]=n.astype('u2')
        dst=output/(chrom+'.npz')
        np.savez_compressed(dst,**tabs)
        with np.load(dst) as f:
            for k,v in tabs.items():assert np.array_equal(v,f[k])
        part=pd.DataFrame(dict(block=block,mate=mate+1,allele=index%2,paired=pair,accepted=(quality>=20)))
        table=part.groupby(['block','mate','allele','paired']).accepted.agg(['size','sum']).reset_index().assign(chrom=chrom,run=run)
        rows.append(table)
        print(run,chrom,len(x),'Q20 matches both mates',dst.stat().st_size,flush=True)
    d=pd.concat(rows)
    write(d,O/f'{run}_q20.tsv.gz')
    print(d.query("paired and mate==1").groupby(['block','allele'])[['size','sum']].sum().unstack())

def report_spikes(run):
    a=np.fromfile(TMP/(run+'.quality')/'controls.bin',dtype='u1').reshape(-1,123)
    rows=[]
    names=definitions()
    assert len(a)>0
    for i,(name,strand,sites) in enumerate(names.values()):
        q=a[a[:,0]==i]
        for block in range(16):
            z=q[q[:,1]==block]
            for pos,(state,cg) in sites.items():
                b=z[:,3+pos];qual=z[:,63+pos]
                ky=(b==67)|(b==84)
                passed=(qual>=53)&(pos>=6)
                rows.append(dict(run=run,control=name,strand=strand,pos=pos,state=state,cg=cg,block=block,n=ky.sum(),C=(b==67).sum(),n_high=(ky&passed).sum(),C_high=((b==67)&passed).sum()))
    ref=read(O/f'{run}_offsets.tsv').query("start==0").reads.sum()
    assert (a[:,2]==1).sum()==ref,(ref,a[:,2].sum())
    d=pd.DataFrame(rows)
    print(run,len(a),'control reads',ref,'verified in prefix')
    print(d.groupby(['block','state'])[['n','C','n_high','C_high']].sum().unstack().to_string())
    write(d,O/f'{run}_spike_blocks.tsv.gz')

if __name__=='__main__':
    if sys.argv[1]=='keys':
        with open(TMP/'controls.txt','wb') as f:
            for k in definitions():f.write(k+b'\n')
    else:
        run=sys.argv[1]
        report_spikes(run)
        pack(run)
