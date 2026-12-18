# investigations/progression/geometry.py
"""Cross-products of disjoint-library contrasts distinguish a global offset from a developmental projection."""
from data import *
from scipy.stats import spearmanr,t as student
from pathlib import Path
import argparse

X=['D','U','y','a','interaction']
BASIS=np.array([[-1,0,1,0],[0,-1,0,1],[-1,1,0,0],[0,0,-1,1],[1,-1,-1,1]],float)
PRED=[('D','a'),('D','y'),('D','interaction'),('D','U'),('y','a')]
REGIONS=['genes','grid','long','ac','atac','ub','me3','ring']


def folds():
    splits=[]
    # Use the two adult batches as independent halves. At P12 there are two
    # animals/pools per sex × genotype. Use every way to choose one per stratum.
    for choice in product([0,1],repeat=4):
        left=np.array([choice[0],choice[1]+2,choice[2]+4,choice[3]+6,8,10,12,14])
        right=np.setdiff1d(np.arange(16),left)
        p=[]
        for cols in [left,right]:
            w=np.zeros((4,16))
            w[np.repeat(np.arange(4),2),cols]=.5
            assert np.all(w.sum(axis=1)==1)
            p.append(BASIS@w)
        assert not np.any(p[0]*p[1])
        assert np.allclose(np.mean(p,axis=0),np.repeat(BASIS,4,axis=1)/4)
        splits.append(p)
    return np.asarray(splits)


CUT=folds()
MEAN=np.repeat(BASIS,4,axis=1)/4


def gram(v,chrom):
    # The first entry uses the full genome. The other entries omit one
    # chromosome and correspond to the actual remaining genomic observations.
    index=np.array([AUTO.index(k) for k in chrom],int)
    n=np.bincount(index,minlength=19)
    assert (n.sum()-n>1).all()
    sums=np.stack([v[index==k].sum(axis=0) for k in range(19)])
    xx=np.stack([v[index==k].T@v[index==k] for k in range(19)])
    def without(z):
        return np.concatenate([z.sum(axis=0,keepdims=True),z.sum(axis=0,keepdims=True)-z],axis=0)
    N=without(n)
    m=without(sums)/N[:,None]
    moments=without(xx)/N[:,None,None]
    assert np.allclose(moments[0],v.T@v/len(v))
    return moments,m


def estimates(H,center):
    # Average in the two directions, using cross-half products only.
    g=(CUT[:,0]@H[:,None,:,:]@CUT[:,1].transpose(0,2,1)).mean(axis=1)
    cross=(g+g.transpose(0,2,1))/2
    naive=MEAN@H@MEAN.T
    return cross,naive


def ratio(num,den):
    return np.divide(num,den,where=den>0,out=np.full_like(num,np.nan,dtype=float))


def fit(panel,metric,v,chrom,direct=False):
    moments,m=gram(v,chrom)
    averages=m@MEAN.T
    rows=[]
    extra=[]
    for adjust in [False,True]:
        H=moments-m[:,:,None]*m[:,None,:] if adjust else moments
        c,n=estimates(H,adjust)
        if direct:
            # Check an individual feature calculation against the moment approach.
            y=v-v.mean(axis=0) if adjust else v
            b=np.mean([((y@a.T).T@(y@d.T))/len(v) for a,d in CUT],axis=0)
            np.testing.assert_allclose((b+b.T)/2,c[0],rtol=1.e-8,atol=1.e-8)
            np.testing.assert_allclose(n[0],(y@MEAN.T).T@(y@MEAN.T)/len(v),rtol=1.e-8,atol=1.e-8)
        for num,den in PRED:
            i=X.index(num)
            j=X.index(den)
            for method,a in [('disjoint',c),('shared',n)]:
                x=a[:,i,i]
                y=a[:,j,j]
                xy=a[:,i,j]
                slope=ratio(xy,x)
                score=ratio(xy**2,x*y)
                score[(x<=0)|(y<=0)]=np.nan
                residual=y-2*slope*xy+slope*slope*x
                shift=averages[:,j]-slope*averages[:,i]
                if not adjust:shift[:]=0.
                f=dict(panel=panel,metric=metric,centered=adjust,method=method,predictor=num,response=den,n=len(v))
                r=dict(**f,x_mean=averages[0,i],y_mean=averages[0,j],x_power=x[0],y_power=y[0],product=xy[0],
                       projected_power=score[0],residual_power=residual[0],
                       x_repeatability=ratio(x,n[:,i,i])[0],y_repeatability=ratio(y,n[:,j,j])[0])
                for name,z in [('slope',slope),('offset',shift),('fraction',score)]:
                    jk=z[1:]
                    h=student.ppf(.975,18)*np.sqrt(18./19*np.sum((jk-jk.mean())**2))
                    r.update({name:z[0],name+'_lo':z[0]-h,name+'_hi':z[0]+h,
                              name+'_min_drop':jk.min(),name+'_max_drop':jk.max()})
                rows.append(r)
                if method=='disjoint' and num=='D' and den=='a':
                    for k,label in enumerate(['all']+AUTO):
                        extra.append(dict(**f,drop=label,slope=slope[k],offset=shift[k],fraction=score[k],
                                          x_power=x[k],y_power=y[k],xy=xy[k]))
    return rows,extra


def split_projection(v):
    # Individual library displacements on the opposite half's control age vector.
    # All scoring libraries are excluded when learning that vector.
    rows=[]
    for k,(a,b) in enumerate(CUT):
        for batch,(train,test) in enumerate([(b,a),(a,b)],1):
            d=v@train[0]
            cols=np.flatnonzero((test!=0).any(axis=0))
            assert np.all(train[:,cols]==0)
            for center in [True,False]:
                x=d-d.mean() if center else d
                # Set zero to the training young-control centroid. Unit distance
                # in this score is its observed control difference across ages.
                baseline=v[:,np.flatnonzero(train[0]<0)].mean(axis=1)
                w=x/(x@x)
                value=w@(v[:,cols]-baseline[:,None])
                for ix,projection in zip(cols,value):
                    rows.append(dict(split=k,adult_batch=batch,centered=center,library=META.sample_id.iat[ix],
                                stage=META.stage.iat[ix],condition=META.condition.iat[ix],score=projection))
    return pd.DataFrame(rows)


def descriptives(panel,metric,z):
    summary=[]
    signs=[]
    for name in ['D','U','y','a','interaction','B1','B2','ctrl_batch','mut_batch','batch','sex']:
        v=z[name]
        summary.append(dict(panel=panel,metric=metric,name=name,n=len(v),nonzero=v.ne(0).sum(),mean=v.mean(),sd=v.std(),
                    positive=v.gt(0).sum(),negative=v.lt(0).sum(),q10=v.quantile(.1),q25=v.quantile(.25),
                    median=v.median(),q75=v.quantile(.75),q90=v.quantile(.9)))
    for a,b in [('y','a'),('D','a'),('D','y'),('D','U'),('B1','B2'),('ctrl_batch','mut_batch'),
                ('batch','a'),('ctrl_batch','a'),('mut_batch','a'),('sex','a')]:
        x=z[a].to_numpy()
        y=z[b].to_numpy()
        rho=spearmanr(x,y).statistic
        r=np.corrcoef(x,y)[0,1]
        for k in [0,1,2]:
            counts=pd.crosstab(np.sign(x)*(np.abs(x)>k),np.sign(y)*(np.abs(y)>k))
            d=counts.reindex(index=[-1,0,1],columns=[-1,0,1],fill_value=0).to_numpy()
            assert d.sum()==len(x)
            kx=['minus','small','plus']
            record={kx[i]+'_'+kx[j]:d[i,j] for i,j in product(range(3),repeat=2)}
            signs.append(dict(panel=panel,metric=metric,x=a,y=b,n=len(x),threshold=k,rho=rho,r=r,**record))
    return summary,signs


def main(choices):
    results=[];omissions=[];distributions=[];directions=[];samples=[]
    for panel in choices:
        t,z=inputs(panel)
        for name,sel in populations(panel,t):
            x=t.loc[sel].reset_index(drop=True)
            print(name,len(x),flush=True)
            for metric,v,observed in measures(z[sel]):
                sense=x.loc[observed].reset_index(drop=True)
                fields=dict(panel=name,metric=metric)
                contrasts=contrast_columns(v)
                a,b=fit(name,metric,v,sense.chrom.to_numpy(),direct=name in ['long','genes'])
                results.extend(a)
                omissions.extend(b)
                c,d=descriptives(name,metric,contrasts)
                distributions.extend(c)
                directions.extend(d)
                if name in ['grid','genes','genes_single','long','atac_loss','atac_gain','ub_gain','ring_gain']:
                    samples.append(split_projection(v).assign(**fields))
                if name in ['grid','genes','long']:
                    keep=pd.concat([sense[['id',*COLUMNS,'ncg']],contrasts],axis=1)
                    write(keep,TAB/f'{name}_{metric}.tsv.gz',float_format='%.9g')
    suffix='' if choices==REGIONS else '_pilot'
    for label,o in [('projection',results),('omissions',omissions),('summary',distributions),('directions',directions),
                    ('pooled_scores',pd.concat(samples,ignore_index=True))]:
        y=pd.DataFrame(o)
        write(y,TAB/(label+suffix+'.tsv.gz'),float_format='%.10g')
    d=pd.DataFrame(results)
    q=d.query("method=='disjoint' and predictor=='D' and response=='a'")
    print(q.query("panel in ['genes','long','grid','genes_single','atac_loss','ring_gain','ub_gain']")[
       ['panel','metric','centered','n','x_mean','y_mean','slope','offset','fraction','x_repeatability','y_repeatability']].round(4).to_string(index=False))
    print(pd.DataFrame(directions).query("panel in ['genes','long','grid'] and x=='y' and y=='a' and threshold==0").round(3).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--panels',choices=REGIONS,nargs='+',default=REGIONS)
    main(p.parse_args().panels)
