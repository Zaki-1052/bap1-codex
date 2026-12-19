# investigations/nanopore/odds.py
"""Cross-chromosome disagreement products to test a fixed strand odds ratio at the same exact word."""
from time import monotonic
import argparse
from data import np,pd,TAB,write,read,profiles
from design import predictor,MICE,safe_ratio
from regions import SPLITS
from summarize import interval
from extended_words import load
import tails

CHANNELS=['T_vs_C','H_vs_M','H_vs_nonH']
CLASS=['A','TM','both','opposed']
ROLES=['high_rep1','high_rep2','both_reps']


def products(raw):
    """Per site and technical assignment: P(high+ modified, low− other), P(high+ other, low− modified).

    The row contains four libraries ordered as CBM2 prep 1,2 then CBM3 prep 1,2.
    The choice of favored strand is made after aggregation by motif.
    """
    c=raw.reshape(len(raw),2,2,2,7).astype('i4')
    den=c[:,:,:,:,:3].sum(axis=4)
    assert den.min()>=5
    h,m,u=np.moveaxis(c[:,:,:,:,:3]/den[:,:,:,:,None],-1,0)
    t=h+m
    pos=np.stack([t,h,h],axis=-1)
    neg=np.stack([u,m,1-h],axis=-1)
    p=pos[:,:,:,0]*neg[:,:,::-1,1]
    q=neg[:,:,:,0]*pos[:,:,::-1,1]
    return np.stack([p,q],axis=-1)


def categories(profile):
    x=predictor(profile,np.arange(4096),'strand')
    a,t=x[:,0],x[:,2]
    return {'A':(np.abs(a)>=1,a<0),'TM':(np.abs(t)>=1,t<0),
            'both':((np.abs(a)>=1)&(np.sign(a)*t>=.5),a<0),
            'opposed':((np.abs(a)>=1)&(np.sign(a)*t<=-.5),a<0)}


def cells(label,arms,chromosome,obs,nchr):
    """Create additive totals within exact oriented sequence, chromosome and trajectory."""
    common=np.intersect1d(label[~arms],label[arms])
    assert len(common)>0
    ix=np.searchsorted(common,label)
    good=(ix<len(common))&(label==common[np.minimum(ix,len(common)-1)])
    k=len(common)
    pos=(chromosome[good]*2+arms[good].astype('i4'))*k+ix[good]
    size=nchr*2*k
    n=np.bincount(pos,minlength=size).reshape(nchr,2,k)
    assert np.array_equal(n.sum(axis=(0,2)),np.bincount(arms[good].astype('i4')))
    values=obs[good].reshape(good.sum(),-1)
    out=np.empty((size,values.shape[1]))
    for j,col in enumerate(values.T):
        out[:,j]=np.bincount(pos,weights=col,minlength=size)
    sums=out.reshape(nchr,2,k,*obs.shape[1:])
    return common,n,sums


def crossed(common,n,sums,classes,omissions):
    """Never use two observations on the same chromosome for the cross-trajectory product."""
    ng,nl=n[:,0],n[:,1]
    pg,qg=sums[:,0,...,0],sums[:,0,...,1]
    pl,ql=sums[:,1,...,0],sums[:,1,...,1]
    same_p=np.einsum('i...,i...->...',pg,ql)
    same_q=np.einsum('i...,i...->...',qg,pl)
    same_n=(ng*nl).sum(0)
    summed=sums.sum(axis=0)
    Ns=n.sum(axis=0)
    for omit in omissions:
        if omit>=0:
            vg,vl=summed-sums[omit]
            p=vg[...,0]*vl[...,1]-same_p+pg[omit]*ql[omit]
            q=vg[...,1]*vl[...,0]-same_q+qg[omit]*pl[omit]
            g,l=Ns-n[omit]
            n_pair=g*l-same_n+ng[omit]*nl[omit]
        else:
            vg,vl=summed
            p=vg[...,0]*vl[...,1]-same_p
            q=vg[...,1]*vl[...,0]-same_q
            g,l=Ns
            n_pair=g*l-same_n
        assert n_pair.min()>=0 and p.min()>-1.e-7 and q.min()>-1.e-7
        # The absolute support may differ by motif. Give the mean over cross-chromosome pairs
        # weight equal to the smaller number of sites, with zero for no such pairs.
        shared=np.minimum(g,l)*(n_pair>0)
        w=safe_ratio(shared,n_pair)
        for tag,(allowed,flip) in classes.items():
            use=allowed[common%4096]&(shared>0)
            if not use.any():raise ValueError(('no cross-chromosome support',omit,tag))
            orientation=flip[common[use]%4096,None,None,None]
            # Swapping high and low strands exchanges numerator and denominator and reverses
            # which preparation supplied the high strand. Preserve both assignments.
            num=np.where(orientation,q[use,:,::-1],p[use])
            den=np.where(orientation,p[use,:,::-1],q[use])
            top=np.einsum('s,s...->...',w[use],num)
            bot=np.einsum('s,s...->...',w[use],den)
            assert top.min()>0 and bot.min()>0
            for j,sample in enumerate(MICE):
                for k,channel in enumerate(CHANNELS):
                    for i,role in enumerate(ROLES):
                        a=top[j,i,k] if i<2 else top[j,:,k].mean()
                        b=bot[j,i,k] if i<2 else bot[j,:,k].mean()
                        yield dict(omit=omit+1,group=tag,sample=sample,channel=channel,role=role,
                                   shared_words=int(use.sum()),count_gain=g[use].sum(),count_loss=l[use].sum(),
                                   matched=shared[use].sum(),cross_pairs=n_pair[use].sum(),
                                   numerator=a,denominator=b,ratio=a/b)


def validate(profile):
    """Enumerate all eligible pairs in a small independent implementation."""
    rng=np.random.default_rng(640829)
    n=3600
    cs=categories(profile)
    idx=np.unique(np.concatenate([rng.choice(np.flatnonzero(mask&(flip==strand)),16,replace=False)
        for mask,flip in cs.values() for strand in [False,True]]))
    # Include many inversion and complement cases in every stratum.
    word=rng.choice(idx,n)
    arm=rng.integers(0,2,n).astype(bool)
    chromosome=rng.integers(0,4,n)
    counts=rng.integers(2,25,(n,4,2,7))
    obs=products(counts)
    common,num,sums=cells(word,arm,chromosome,obs,4)
    fast=pd.DataFrame(crossed(common,num,sums,cs,[-1,2]))
    for omit in [-1,2]:
        for group in CLASS:
            allowed,flip=cs[group]
            a=np.zeros((2,2,3))
            b=np.zeros_like(a)
            for w in idx[allowed[idx]]:
                g=np.flatnonzero((word==w)&~arm&(chromosome!=omit))
                l=np.flatnonzero((word==w)&arm&(chromosome!=omit))
                i,j=np.where(chromosome[g,None]!=chromosome[l])
                if not len(i):continue
                hi=int(flip[w])
                for mouse in range(2):
                    for tech in range(2):
                        def pq(row):
                            high=counts[row,2*mouse+tech,hi,:3]
                            low=counts[row,2*mouse+1-tech,1-hi,:3]
                            hh,mh,ch=(high/high.sum(1,keepdims=True)).T
                            hl,ml,cl=(low/low.sum(1,keepdims=True)).T
                            return np.array([(hh+mh)*cl,hh*ml,hh*(1-hl)]),np.array([(hl+ml)*ch,hl*mh,hl*(1-hh)])
                        pg,qg=pq(g[i])
                        pl,ql=pq(l[j])
                        a[mouse,tech]+=min(len(g),len(l))*(pg*ql).mean(1)
                        b[mouse,tech]+=min(len(g),len(l))*(qg*pl).mean(1)
            for row in fast[(fast.group==group)&(fast.omit==omit+1)].itertuples():
                key=(MICE.index(row.sample),slice(None) if row.role=='both_reps' else ROLES.index(row.role),
                     CHANNELS.index(row.channel))
                np.testing.assert_allclose([row.numerator,row.denominator],[a[key].mean(),b[key].mean()],
                                           rtol=1.e-12,atol=1.e-10)
    print('all direct enumerations agree',len(fast),'tests',flush=True)


def run():
    profile=profiles()
    validate(profile)
    classes=categories(profile)
    d=tails.get()
    sequences=load(d)
    scores=products(d['raw'])
    rows=[]
    for length,word in sequences.items():
        for key in SPLITS:
            start=monotonic()
            gain=d['groups']['gain',key]
            loss=d['groups']['loss',key]
            take=(gain|loss)&(word>=0)
            cl,n,tot=cells(word[take],loss[take],d['chrom'][take].astype('i4')-1,scores[take],19)
            rows.extend(dict(length=length,split=key,**row) for row in crossed(cl,n,tot,classes,range(-1,19)))
            print(length,key,'shared motifs',len(cl),'seconds',round(monotonic()-start,1),flush=True)
            del tot
    write(pd.DataFrame(rows),TAB/'odds_omissions.tsv.gz',float_format='%.12g')


def summarize():
    d=read(TAB/'odds_omissions.tsv.gz',dtype={'split':str})
    result=[]
    for (length,group,role,channel),part in d.groupby(['length','group','role','channel']):
        expected=pd.MultiIndex.from_product([MICE,SPLITS,np.arange(20)])
        values=part.set_index(['sample','split','omit']).reindex(expected)
        assert values.notna().all().all()
        r=np.log(values.ratio.to_numpy().reshape(2,4,20))
        for sample,measures in zip([*MICE,'mice'],[r[0],r[1],r.mean(axis=0)]):
            support=values.reset_index().query('omit==0')
            q={k:np.exp(v) for k,v in interval(measures).items()}
            sizes={k+'_min':int(support[k].min()) for k in ['matched','count_gain','count_loss','shared_words','cross_pairs']}
            result.append(dict(length=length,group=group,role=role,sample=sample,channel=channel,**q,**sizes))
    table=pd.DataFrame(result)
    write(table,TAB/'odds.tsv',float_format='%.10g')
    print(table[(table['sample']=='mice')&(table.role=='both_reps')].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['all','summary','validate'])
    mode=p.parse_args().mode
    if mode=='validate':validate(profiles())
    else:
        if mode=='all':run()
        summarize()
