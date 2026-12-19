# investigations/sequence/strand_signature.py
"""At a single dyad, compare the normalized strand score difference with the observed C fraction difference."""
from common import *
from grid import get,pref
from cross_assembly import matches
from em_genome import ROOT,COUNT,TAB,KEEP
import argparse,json
from scipy.stats import t as student
from time import monotonic

ASSAY=['either','r1','r2','single','no_dup_filter','earlier','later','middle_length']
TAGS=['A','B','TM','TH','E1','E2','D1','negative']
SUBSETS={'marginal':['TM'],'relative':['TM','A','B','D1'],'first':['E1','A','B','D1'],
         'separate':['TM','TH','A','B','D1'],'shifted':['negative']}
PCT=['mean_plus','mean_minus','levels','favorable','unfavorable','gap','mean_dx','pct_higher','pct_lower','pct_equal']


def recover(c,r,first):
    base=ROOT/r.run
    entry=json.loads((base/'complete.json').read_text())
    assert entry['input']['sra_url']==r.archive and entry['input']['spot_count']==COUNT
    path=base/f'{c}.ev'
    assert entry['sha256'][c]==hash_file(path)
    v=np.fromfile(path,dtype='<u8')
    pos=(v>>32).astype('i4')
    rev=((v>>31)&1).astype('i4')
    mate=((v>>30)&1).astype('i4')
    insert=((v>>15)&1023).astype('i4')
    ct=((v>>10)&1).astype('i4')
    block=(v>>11)&15
    assert np.all(np.diff(block.astype('i4'))>=0)
    ids=np.searchsorted(first,pos)
    allow=(ids<len(first))&(first[np.minimum(ids,len(first)-1)]==pos)
    # Full pair duplicates are fragment endpoints at the same dyad, strand and mate.
    # Single-read sensitivity does not require a partner and instead deduplicates
    # at the mapped read's start. Order has no dependence on the call.
    paired=insert>0
    unique=~pd.Series(v>>15).duplicated().values
    single=~pd.Series(v>>25).duplicated().values
    retain=paired&unique
    loc=ids*2+rev
    output={}
    for method,valid in [('either',retain),('single',single),('no_dup_filter',paired),('earlier',retain&(block<8)),
                    ('later',retain&(block>=8)),('middle_length',retain&(insert>=250)&(insert<=600))]:
        ix=valid&allow
        assert (loc[ix]>=0).all() and (loc[ix]<len(first)*2).all()
        d=pd.DataFrame(dict(index=loc[ix].astype('i4'),mate=mate[ix],m=ct[ix])).groupby(['index','mate'],sort=True).m.agg(['size','sum']).reset_index()
        # Prefer all R1 observations to R2 observations if any R1 exists at a given strand.
        sets={method:d.drop_duplicates('index',keep='first')}
        if method=='either':
            for k in [0,1]:sets['r'+str(k+1)]=d[d.mate==k]
        for tag,g in sets.items():
            positions=g['index'].values//2
            k=np.flatnonzero(np.diff(positions)==0)
            use=positions[k]
            assert len(np.unique(use))==len(k)
            assert ((g['index'].values[k]%2==0)&(g['index'].values[k+1]%2==1)).all()
            f=g['sum'].values/g['size'].values
            output[tag]=(use,f[k],f[k+1])
    assert set(output)==set(ASSAY)
    return output


def differences(codes,shift,reverse,profiles):
    # scores on the original strand and its reverse complement (the seventh
    # column contains the secondary ordinal DNMT1 grouping).
    a=profiles[-2,:,:7]
    x=a[codes]-a[reverse[codes]]
    np.testing.assert_allclose(x,profiles[-2,codes,:7]-profiles[-1,codes,:7],atol=1e-10)
    nearby=a[shift,2]-a[reverse[shift],2]
    return np.column_stack([x,nearby])


def by_chrom(pos,codes,shifted,valid,calls,r,profile,c):
    _,comp,refs,risk=profile
    rows=[];mat=[]
    for name,(idx,plus,minus) in calls.items():
        ok=valid[idx]&(codes[idx]>=0)&(shifted[idx]>=0)
        cg=codes[idx[ok]]
        x=differences(cg,shifted[idx[ok]],comp,refs)
        p=100*plus[ok];q=100*minus[ok]
        dx=x[:,2]
        t=np.abs(dx)>=1.
        high=np.where(dx[t]>0,p[t],q[t])
        low=np.where(dx[t]>0,q[t],p[t])
        full=np.column_stack([np.ones(len(p)),x,p-q])
        moment=full.T@full
        row=dict(chrom=c,run=r.run,material=r.material,genotype=r.genotype,rep=r.rep,
                 rule=name,observed=len(idx),n=len(cg),sum_plus=p.sum(),sum_minus=q.sum(),
                 strong=int(t.sum()),high=high.sum(),low=low.sum(),dx=np.abs(dx[t]).sum(),
                 higher=int((high>low).sum()),lower=int((high<low).sum()),ties=int((high==low).sum()))
        rows.append(row);mat.append(moment)
        if name=='either' and len(cg)>200:
            for model,keys in SUBSETS.items():
                cols=[0]+[1+TAGS.index(u) for u in keys]
                xv=full[:,cols]
                beta=np.linalg.lstsq(xv,p-q,rcond=None)[0]
                np.testing.assert_allclose(beta,np.linalg.solve(moment[cols][:,cols],moment[cols,-1]),atol=1.e-8)
    return rows,mat


def estimates(r,raw,mat):
    out=[]
    for rule,part in raw.groupby('rule',sort=False):
        assert list(part.chrom)==AUTO
        a=mat[part.index]
        s=part[['n','strong','sum_plus','sum_minus','high','low','dx','higher','lower','ties']].to_numpy(float)
        b=np.concatenate([s.sum(0,keepdims=True),(s.sum(0)-s)],axis=0)
        n,m,p,q,h,l,x,u,v,w=b.T
        assert np.all(u+v+w==m)
        assert min(m)>0 and min(n)>0
        vals=dict(zip(PCT,[p/n,q/n,(p+q)/2/n,h/m,l/m,(h-l)/m,x/m,100*u/m,100*v/m,100*w/m]))
        d=a.sum(0,keepdims=True)
        z=np.concatenate([d,d-a])
        assert (z[:,0,0]==n).all()
        for mode,names in SUBSETS.items():
            loc=[0]+[1+TAGS.index(x) for x in names]
            xx=z[:,loc][:,:,loc]
            if np.linalg.cond(xx).max()>=10000:raise ValueError((r.run,rule,mode,'conditioning'))
            beta=np.linalg.solve(xx,z[:,loc,-1,None]).squeeze(-1)
            for field,vector in zip(['constant']+names,beta.T):vals[mode+'_'+field]=vector
        meta=dict(run=r.run,genotype=r.genotype,material=r.material,rep=r.rep,rule=rule,observed=part.observed.sum(),
                  dyads=int(n[0]),strong=int(m[0]),higher=int(u[0]),lower=int(v[0]),ties=int(w[0]))
        for name,c in vals.items():
            hw=student.ppf(.975,18)*np.sqrt(18/19*np.sum((c[1:]-c[1:].mean())**2))
            out.append(dict(**meta,quantity=name,value=c[0],lo=c[0]-hw,hi=c[0]+hw))
    return pd.DataFrame(out)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['first','first_pair','complete'])
    cfg=p.parse_args().mode
    samples=read(TAB/'gu_sequencing.tsv')
    if cfg=='first':samples=samples[samples.run=='SRR16892995']
    if cfg=='first_pair':samples=samples[samples.run.isin(['SRR16892995','SRR13360092'])]
    raw=[];moment=[];profile=pref.load()
    for c in AUTO:
        t=monotonic()
        pos,code,shift,_=get(c)
        same=matches(c)
        for r in samples.itertuples():
            pairs=recover(c,r,pos)
            rows,values=by_chrom(pos,code,shift,same,pairs,r,profile,c)
            raw+=rows;moment+=values
        print(c,'records',len(raw),'seconds',round(monotonic()-t,1),flush=True)
    stats=pd.DataFrame(raw)
    moments=np.stack(moment)
    out=pd.concat([estimates(r,stats[stats.run==r.run],moments) for r in samples.itertuples()],ignore_index=True)
    cols=['marginal_TM','relative_TM','first_E1','shifted_negative','gap','mean_dx','levels']
    print(out[out.quantity.isin(cols)].pivot(index=['run','rule','dyads','strong'],columns='quantity',values='value').round(3).to_string())
    write(stats,TAB/f'genomic_strands_{cfg}_sums.tsv.gz')
    write(out,TAB/f'genomic_strands_{cfg}.tsv.gz')
    np.savez_compressed(TAB/f'genomic_strands_{cfg}.npz',moments=moments,columns=['constant',*TAGS,'difference'])


if __name__=='__main__':main()
