# investigations/dyads/within.py
"""Compare baseline-matched positions inside the same element without using that DNA for evaluation."""
from conditional import *

def unique_key(levels):
    code=np.zeros(len(levels[0]),np.int64)
    for ref in levels:
        arr=np.asarray(ref)
        assert arr.min()>=0 and np.all(arr==arr.astype('i8'))
        assert code.max()<(2**62)//(1+int(arr.max()))
        code=code*(1+int(arr.max()))+arr.astype('i8')
    return np.unique(code,return_inverse=True)[1]


def weights(region,cell,arm):
    # Exact support per stratum, with mass proportional to number of sampled sites
    # times the probability of the other window. Each usable element gets total mass 1.
    total=np.bincount(cell,minlength=cell.max()+1)
    n0=np.bincount(cell,weights=arm==0,minlength=len(total))
    n1=np.bincount(cell,weights=arm==1,minlength=len(total))
    mass=np.divide(n0*n1,n0+n1,out=np.zeros_like(n1),where=n0*n1>0)
    z=(n0*n1>0)[cell]&(arm!=2)
    w=mass[cell[z]]/np.where(arm[z]==0,n0[cell[z]],n1[cell[z]])
    denom=np.bincount(region[z],weights=w,minlength=region.max()+1)/2
    u=np.zeros(len(region))
    u[z]=w/denom[region[z]]
    for key in [region,cell]:
        a=np.bincount(key,weights=u*(arm==0))
        b=np.bincount(key,weights=u*(arm==1))
        np.testing.assert_allclose(a,b,atol=1.e-7)
    labels=np.bincount(region,weights=u*(arm==0))
    mask=labels>0
    np.testing.assert_allclose(labels[mask],1.,atol=1.e-7)
    return u,mask


def tilt(region,values,width,limit):
    # Within window × element × baseline s stratum. Require measurable modified
    # substrate and compare maximum and minimum observed control h/s on held-out DNA.
    s=values[:,0]
    h=values[:,1]
    cats=np.rint(s*20).astype(int)//(20*width)
    cell=unique_key([region,cats])
    good=(s>=10)&(s<90)
    f=np.divide(h,s,where=good,out=np.full_like(s,np.nan))
    k=cell.max()+1
    lo=np.full(k,np.inf);hi=np.full(k,-np.inf)
    np.minimum.at(lo,cell[good],f[good]);np.maximum.at(hi,cell[good],f[good])
    keep=good&(hi-lo>=limit-1.e-8)[cell]
    arm=np.where(keep&(np.abs(f-hi[cell])<=1.e-8),0,np.where(keep&(np.abs(f-lo[cell])<=1.e-8),1,2))
    return cell,arm


def summary(panel,rule,scope,pair,zone,region,cell,arm,x,chrom):
    w,used=weights(region,cell,arm)
    n=used.sum()
    details=dict(panel=panel,rule=rule,test=scope,pair=pair,n=n,available=len(used),
                 n0=int((w[arm==0]>0).sum()),n1=int((w[arm==1]>0).sum()))
    if n<20:return [],details
    samples=used[region]
    q=[('matched',w,arm)]
    if scope=='spatial':
        base=np.zeros(len(region))
        for z in [0,1]:
            keep=samples&(zone==z)
            base[keep]=1./np.bincount(region[keep])[region[keep]]
        q.append(('all_same_elements',base,zone))
    result=[]
    for mode,wt,groups in q:
        a=[]
        for j in [0,1]:
            clip=(groups==j)&(wt>0)
            totals=np.bincount(chrom[clip],weights=wt[clip],minlength=19)
            assert np.isclose(totals.sum(),n)
            den=omit(totals)
            assert (den>0).all()
            tmp=np.column_stack([np.bincount(chrom[clip],weights=wt[clip]*col[clip],minlength=19) for col in x.T])
            mean=omit(tmp)/den[:,None]
            record=dict(zip(FEATURES,mean.T))
            for ratio,f,b in [('log_SU','Sgain','Sloss'),('log_HM','Hgain','Hloss')]:
                if np.min(record[f])>0 and np.min(record[b])>0:
                    record[ratio]=np.log2(record[f]/record[b])
            a.append(record)
        for key in a[0]:
            if key not in a[1]:continue
            y=a[0][key];v=a[1][key]
            result.append(dict(**details,mode=mode,metric=key,first=y[0],second=v[0],**interval(y-v)))
    return result,details


def main():
    tables=[];counts=[]
    for name in TAGS:
        y,w,chrom,zone,reg,dyad=sample(name)
        locus=unique_key([chrom,reg])
        assert len(np.unique(locus))==round(w.sum()/2)
        for i,j in CHOICES:
            x=site_metrics(y,i,j)
            pair=f'{i}_{j}'
            for rule in ['S10','S5','S1','MH10','MH5','MH2.5']:
                if rule=='S10':v=np.rint(x[:,0]*20).astype(int)//200
                elif rule=='MH10':
                    h=np.rint(x[:,1]*20).astype(int)
                    m=np.rint((x[:,0]-x[:,1])*20).astype(int)
                    v=(m//200)*11+h//200
                else:v=categories(x,rule)
                cell=unique_key([locus,v])
                a,b=summary(name,rule,'spatial',pair,zone,locus,cell,zone,x,chrom)
                tables.extend(a);counts.append(b)
            for k,label in enumerate(['core','flank']):
                z=zone==k
                loc=unique_key([locus[z]])
                for width,limit in [(5,.2),(10,.2),(5,.1)]:
                    cell,arm=tilt(loc,x[z],width,limit)
                    a,b=summary(name,f'bin{width}_delta{int(limit*100)}','high_share_'+label,pair,zone[z],
                                loc,cell,arm,x[z],chrom[z])
                    tables.extend(a);counts.append(b)
        print(name,len(tables),flush=True)
    d=pd.DataFrame(tables)
    write(pd.DataFrame(counts),TAB/'within_counts.tsv')
    write(d,TAB/'within_splits.tsv.gz',float_format='%.10g')
    keys=['panel','test','rule','mode','metric']
    t=d.groupby(keys).agg(n_min=('n','min'),n_max=('n','max'),n_total=('available','max'),splits=('pair','size'),
                          first=('first','mean'),second=('second','mean'),gap=('value','mean'),min_gap=('value','min'),
                          max_gap=('value','max'),min_lo=('lo','min'),max_hi=('hi','max')).reset_index()
    write(t,TAB/'within_average.tsv',float_format='%.10g')
    print(t.query("mode=='matched' and panel in ['atac_loss','atac_gain','ub_gain'] and rule in ['S5','MH5','bin5_delta20']").
          pivot(index=['panel','test','rule','n_min','n_max'],columns='metric',values='gap')[
              ['train_S','train_H','ctrl_S','ctrl_H','M','H','S','MH','log_SU']].round(3).to_string())


if __name__=='__main__':main()
