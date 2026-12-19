# investigations/tet_reference/code/history_balance.py
"""Hold the same P7 and density distribution across histories, windows and six channels."""
from direct_summary import *
from collections import defaultdict

def profile(x,groups,terms):
    # Reshape to stratum x six-channel x history x window.
    ind=pd.MultiIndex.from_product([AUTO,range(64),groups,terms])
    z=x.set_index(['chrom','stratum','group','window']).reindex(ind,fill_value=0)
    t={}
    for key in ['n','c','p']:
        a=z[[lab+'_'+key for lab in LABELS]].to_numpy()
        t[key]=a.reshape(len(AUTO),64,len(groups),len(terms),6)
    return t

def estimate(x,sets,parts,mode):
    a=profile(x,sets,parts)
    n=a['n']
    total=n.sum(0)
    base=np.all(total>0,axis=(1,2,3))
    if not base.any():return [],[]
    inv=1/total[base]
    w=inv/inv.sum((1,2,3),keepdims=True)
    mass=(total[base]*w).sum(0)
    assert np.allclose(mass,mass.flat[0])
    eff=mass**2/(total[base]*w*w).sum(0)
    den=(n[:,base]*w).sum(1)
    denom=np.einsum('ab,bijk->aijk',REPS,den)
    if eff.min()<50 or denom.min()<=0:return [],[]
    meta=dict(mode=mode,late=sets[0],other=sets[1],strata=base.sum(),min_eff=eff.min())
    supp=[]
    for i,group in enumerate(sets):
        for j,window in enumerate(parts):
            for z,channel in enumerate(LABELS):
                supp.append(dict(**meta,group=group,window=window,channel=channel,n=total[:,i,j,z].sum(),n_used=total[base,i,j,z].sum(),effective=eff[i,j,z]))
    rows=[]
    for correction,num in [('none',a['c']),('p7',a['c']-a['p'])]:
        values=100*np.einsum('ab,bijk->aijk',REPS,(num[:,base]*w).sum(1))/denom
        for ctl,k in [('WT1',2),('WT2',4),('mean',None)]:
            ref=(values[...,2:4]+values[...,4:6])/2 if k is None else values[...,k:k+2]
            delta=values[...,:2]-ref
            v0=delta[:,:,0];d={parts[0]:v0}
            if len(parts)==2:
                d['flank']=delta[:,:,1]
                d['spatial']=v0-d['flank']
            for area,r in d.items():
                for term,v in [(sets[0],r[:,0]),(sets[1],r[:,1]),('difference',r[:,0]-r[:,1])]:
                    for mark,score in [('h',v[:,1]-v[:,0]),('s',v[:,1]),('m',v[:,0])]:
                        lo,hi=np.quantile(score[1:],[.025,.975])
                        rows.append(dict(**meta,correction=correction,control=ctl,window=area,term=term,mark=mark,value=score[0],lo=lo,hi=hi))
    return rows,supp

if __name__=='__main__':
    x=pd.read_parquet(O/'direct_bins.parquet')
    rows=[];supp=[]
    for mode,frame in x.groupby('mode'):
        for a,b in GROUPS:
            parts=['gene'] if a.startswith(('long','Brd','paired','tails','active')) else ['core','flank']
            records,counts=estimate(frame,[a,b],parts,mode)
            rows+=records;supp+=counts
    z=pd.DataFrame(rows)
    print(z.query("mode=='r1' and term=='difference' and correction=='none' and mark=='h' and window in ['spatial','gene'] and control=='mean'").round(2).to_string(index=False))
    write(z,O/'history_balance.tsv.gz')
    write(pd.DataFrame(supp),O/'history_support.tsv.gz')
