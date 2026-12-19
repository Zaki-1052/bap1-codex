# reviews/strand_audit/summarize.py
"""Generate additive summaries by mouse, chromosome, selection and plus-strand motif."""
from collect import np,pd,Q,K,A

def describe(chrom):
    with np.load(K/f'{chrom}.npz') as z:
        code,counts,n,change,adult,repeat,gc=[z[k] for k in ('code','counts','n','change','adult','repeat','gc')]
    depth=counts.sum(3).astype(float)
    rate=counts[:,:,:,0]/np.maximum(1,depth)
    ww=np.repeat(np.arange(len(n)),n)
    records={}
    balance=[]
    for b in range(2):
        d=depth[:,2*b:2*b+2,:]
        m=rate[:,2*b:2*b+2,:]
        delta=change[:,2*b:2*b+2]
        gain=delta>=20
        stable=np.abs(delta)<=5
        weights={'gain':gain.mean(1),'loss':(delta<=-20).mean(1),
                 'stable':stable.mean(1),'gain1':gain[:,0],'gain2':gain[:,1],
                 'intersection':gain.all(1),'no_repeat':gain.mean(1)*(~repeat)}
        # Alternate screens contribute half weight each. Use the same chromosome and
        # adult control modification decile to weight matched stable windows.
        strata=np.clip((adult[:,b]//10).astype(int),0,9)
        den=np.bincount(strata,weights=weights['stable']*n,minlength=10)
        num=np.bincount(strata,weights=weights['gain']*n,minlength=10)
        assert (den>0).all()
        weights['matched']=weights['stable']*(num/den)[strata]
        for group,w in weights.items():
            mask=w[ww]>0
            site=np.where(mask)[0]
            weight=w[ww[mask]].astype('f8')
            idx=code[mask]
            depth_good=d[mask]>0
            met=m[mask]
            balance.append(dict(pair=b+1,chrom=chrom,group=group,sites=mask.sum(),windows=(w>0).sum(),mass=weight.sum(),
                                adult_mean=np.average(adult[:,b],weights=n*w),
                                gc=np.average(gc,weights=n*w)))
            stat={}
            def hist(key,selected,values=None):
                mass=weight[selected]
                if values is not None: mass=mass*values[selected]
                stat[key]=np.bincount(idx[selected],weights=mass,minlength=4096)
            hist('grid',slice(None))
            for j,label in enumerate(['c','m']):
                plus,minus=met[:,j,:].T
                plus_ok,minus_ok=depth_good[:,j,:].T
                both=plus_ok&minus_ok
                hist(label+'asym',slice(None),plus_ok*1.-minus_ok)
                hist(label+'strand',slice(None),plus_ok*1.+minus_ok)
                for suffix,test in [('both',both),('one',np.all(d[mask,j,:]==1,axis=1))]:
                    hist(label+suffix,test)
                    hist(label+suffix+'diff',test,plus-minus)
                    hist(label+suffix+'total',test,(plus+minus)*.5)
                    hist(label+suffix+'10',test,plus*(1-minus))
                    hist(label+suffix+'01',test,minus*(1-plus))
            for j,label in enumerate(['plus','minus']):
                # Restrict to a shared observed orientation, with no opposite strand in either mouse.
                only=depth_good[:,:,j].all(1)&(~depth_good[:,:,1-j].any(1))
                hist(label,only)
                hist(label+'diff',only,met[:,1,j]-met[:,0,j])
                hist(label+'10',only,met[:,1,j]*(1-met[:,0,j]))
                hist(label+'01',only,met[:,0,j]*(1-met[:,1,j]))
            records[str(b+1)+'_'+group]=np.array(list(stat.values()))
    np.savez_compressed(K/f'{chrom}.agg.npz',columns=list(stat),**records)
    return balance

if __name__=='__main__':
    out=[]
    for chrom in A:
        out.extend(describe(chrom))
        print(chrom)
    pd.DataFrame(out).to_csv('results/selection.tsv',sep='\t',index=False)
