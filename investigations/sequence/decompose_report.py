# investigations/sequence/decompose_report.py
"""Check the identity on both scales and compare age and genotype responses."""
from decompose import *
from summarize import ORDER,ranges
import statsmodels.api as sm

INPUTS=['T','H','amount','remainder','cross_T','cross_H','cross_amount','cross_remainder',
        'sample1_T','sample1_H','sample2_T','sample2_H']
COMPARE=[('loss','stable'),('loss','gain'),('loss_far','stable_far'),('loss_P20','stable_P20'),
         ('gain_both','gain_neither'),('loss_ac_loss','gain_ac_loss')]
TARGET=['common','formation']
KEY_GROUP=['series','group','model','feature','effect','component']


def square(f):
    m=np.zeros((*f.shape[:-1],P,P))
    m[...,TRI[0],TRI[1]]=f
    m[...,TRI[1],TRI[0]]=f
    return m


def split_sums(values):
    i=len(DETAIL);j=i+NPACK;k=j+NPACK;l=k+P*len(SCORES)
    x=square(values[...,i:j])
    weight=square(values[...,j:k])
    y=values[...,k:l].reshape(*x.shape[:-1],len(SCORES))
    singles=values[...,l:].reshape(*x.shape[:-1],4)
    return x,weight,np.concatenate([y,singles],axis=-1)


def solve(values,method):
    x,w,y=split_sums(values)
    cols=[FEATURES.index(f) for f in MODELS[method]]
    result=np.empty((*x.shape[:-2],len(cols),len(INPUTS)))
    for mat,indices in [(x,[0,1,2,3,8,9,10,11]),(w,[4,5,6,7])]:
        xx=mat[...,cols,:][...,:,cols]
        xy=y[...,cols,:][...,:,indices]
        q=np.linalg.cond(xx)
        if not np.isfinite(q).all() or q.max()>1e5:raise ValueError((method,'conditioning',q.max()))
        result[...,indices]=np.linalg.solve(xx,xy)
    np.testing.assert_allclose(result[...,1],result[...,2]+result[...,3],atol=2e-8)
    np.testing.assert_allclose(result[...,5],result[...,6]+result[...,7],atol=2e-8)
    np.testing.assert_allclose(result[...,:2],(result[...,8:10]+result[...,10:12])/2,atol=2e-8)
    return result


def exercise():
    # Test both calculations against independent direct enumeration including
    # a zero-T window with H positive and a window with no modification.
    rng=np.random.default_rng(26414)
    n=rng.integers(2,12,24)
    windows=np.repeat(np.arange(len(n)),n)
    u=rng.normal(size=(len(windows),P))
    v=rng.uniform(10,90,size=(len(windows),4))
    v[windows==1]=0
    v[windows==2,0]=0
    v[windows==2,2]=0
    first,n,w,xx=design(u,windows)
    out=moment(v,first,n,w,xx).sum(axis=0)
    assert out[2]==2 and out[3]==1
    for method in TARGET:
        b=solve(out,method)
        cols=[FEATURES.index(f) for f in MODELS[method]]
        fixed=pd.get_dummies(windows,dtype=float).to_numpy()
        design_matrix=np.column_stack([u[:,cols],fixed])
        weights=[];outcomes=[]
        for j in range(len(n)):
            z=v[windows==j]
            at,ah,bt,bh=z.mean(0)
            amount=z[:,[0,2]].mean(1)*(ah+bh)/(at+bt) if at+bt>0 else np.zeros(n[j])
            t=(at+bt)/2
            vals=np.column_stack([z[:,[0,2]].mean(1),z[:,[1,3]].mean(1),amount,
                        z[:,[1,3]].mean(1)-amount])
            for k in range(n[j]):
                a,h,r,l=z[k]
                if t>0:
                    cz=np.array([a*bt+r*at,h*bt+l*at,a*bh+r*ah,h*bt+l*at-a*bh-r*ah])/(2*t)
                else:cz=np.zeros(4)
                weights.append(np.r_[[1.]*4,[t]*4,[1.]*4]/n[j])
                outcomes.append(np.r_[vals[k],cz,z[k]])
        for col,(y,wt) in enumerate(zip(np.asarray(outcomes).T,np.asarray(weights).T)):
            # A zero-T window has no weight in a crossed fit. Its (otherwise
            # all-zero) intercept has no definition and is left out of this check.
            active=wt>0
            keep=np.any(design_matrix[active]!=0,axis=0)
            assert keep[:len(cols)].all()
            d=design_matrix[active][:,keep]
            assert np.linalg.matrix_rank(d)==d.shape[1]
            glm=sm.WLS(y[active],d,weights=wt[active]).fit()
            np.testing.assert_allclose(glm.params[:len(cols)],b[:,col],rtol=1e-8,atol=1e-8)
    # Homogeneous within-window H/T implies exactly zero for both remainders
    # even at preferentially depleted sites.
    s=rng.uniform(.05,.6,len(n))[windows]
    v[:,1]=v[:,0]*s;v[:,3]=v[:,2]*s
    test=solve(moment(v,first,n,w,xx).sum(0),'common')
    np.testing.assert_allclose(test[:,[3,7]],0,atol=1e-9)
    print('Both models verified against explicit window intercepts. Constant share gives zero residuals.',flush=True)


def combine(b):
    if b.shape[-3]==2:
        return np.concatenate([b,b[...,1:2,:,:]-b[...,0:1,:,:]],axis=-3),OUTSIDE+['He_age']
    assert b.shape[-3]==4
    a,y,c,m=np.moveaxis(b,-3,0)
    return np.stack([a,y,c,m,y-a,m-c,c-a,m-y,m-c-y+a],axis=-3),LAB+['P12','adult','normal','mut_age','interaction']


def index(stage):
    i=read(TAB/f'decomposition_{stage}_index.tsv.gz',dtype={'split':str})
    assert not i.duplicated(KEY+['sample']).any()
    path=TAB/f'decomposition_{stage}.npz'
    with np.load(path) as z:
        rows=z['v']
        assert list(z['columns'])==DETAIL and list(z['features'])==FEATURES and list(z['scores'])==SCORES
    assert rows.shape==(len(i),WIDTH) and np.array_equal(i.record,np.arange(len(i)))
    names=LAB if stage=='lab' else OUTSIDE
    lookup=pd.MultiIndex.from_product([ORDER,AUTO,names],names=['split','chrom','sample'])
    heads=['windows','dyads']
    for (series,group),d in i.groupby(['series','group']):
        sel=d.set_index(['split','chrom','sample']).reindex(lookup,fill_value=-1)
        m=sel.record.values
        v=np.where(m[:,None]>=0,rows[m],0)
        q=np.maximum(0,sel[heads].values)
        arr=np.column_stack([q,v]).reshape(4,19,len(names),-1)
        totals=arr.sum(1,keepdims=True)
        a=np.concatenate([totals,totals-arr],axis=1)
        support=a[...,:2]
        assert (support.min(axis=2)==support.max(axis=2)).all()
        yield dict(series=series,group=group),names,support[...,0,:].astype(int),a[...,2:]


def report(info,model,out):
    vals,names=combine(out)
    calc=ranges(vals)
    idx=pd.MultiIndex.from_product([names,MODELS[model],INPUTS],names=['effect','feature','component'])
    tbl=pd.DataFrame({key:stat.ravel() for key,stat in calc.items()},index=idx).reset_index()
    return tbl.assign(**info,model=model)


def verify_prior(stage,d):
    previous=read(TAB/('lab_effects.tsv.gz' if stage=='lab' else 'published_effects.tsv.gz'))
    if stage=='lab':p=previous.query("source=='lab' and spec=='all'")
    else:p=previous.query("source=='he' and spec=='d3'")
    p=p[p.group.isin(GROUPS)&p.model.isin(TARGET)&p.version.eq('primary')&p.outcome.isin(['total','H'])]
    now=d[(d.series==stage)&d.group.isin(GROUPS)&d.component.isin(['T','H'])].copy()
    now['outcome']=now.component.replace({'T':'total'})
    joined=p.merge(now,on=['model','group','feature','effect','outcome'],validate='one_to_one')
    assert len(joined)==len(p)==len(now)
    for field in ['value','lo','hi','split_low','split_high']:
        np.testing.assert_allclose(joined[field+'_x'],joined[field+'_y'],atol=1e-7)
    for nm in ['tiles_min','tiles_max','dyads_min','dyads_max']:
        np.testing.assert_array_equal(joined[nm+'_x'],joined[nm+'_y'])
    print(stage,'verified T and H levels/slopes common with original estimates',len(p),flush=True)


def main(stage):
    results=[];failed=[];raw=[];profiles={};checks=[]
    for info,names,support,arr in index(stage):
        count=support[:,0]
        tag=dict(**info,tiles_min=count[:,0].min(),tiles_max=count[:,0].max(),
                      dyads_min=count[:,1].min(),dyads_max=count[:,1].max())
        if tag['tiles_min']<200 or support[...,0].min()<40:
            failed.append(dict(**tag,why='under 200 total windows or <40 after a chromosome omission'))
            continue
        for j,s in enumerate(ORDER):
            for k,obs in enumerate(names):
                q=dict(zip(DETAIL,arr[j,0,k,:len(DETAIL)]))
                for v in ['T','H','T1','T2','H1','H2']:q[v]/=count[j,0]
                raw.append(dict(**info,sample=obs,split=s,windows=count[j,0],dyads=count[j,1],**q))
        for model in TARGET:
            fit=solve(arr,model)
            profiles[info['series'],info['group'],model]=fit
            results.append(report(tag,model,fit))
            for u,v in COMPARE:
                if u!=info['group']:continue
                checks.append((tag,model,v))
    contrasts=[]
    for tag,model,v in checks:
        key=tag['series'],tag['group'],model
        key2=tag['series'],v,model
        if key2 in profiles:
            contrasts.append(report(dict(**tag,other=v),model,profiles[key]-profiles[key2]))
    d=pd.concat(results,ignore_index=True)
    assert not d.duplicated(KEY_GROUP).any()
    verify_prior(stage,d)
    write(d,TAB/f'decomposed_{stage}.tsv.gz',float_format='%.10g')
    write(pd.concat(contrasts,ignore_index=True),TAB/f'decomposition_contrasts_{stage}.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(failed),TAB/f'decomposition_ineligible_{stage}.tsv')
    write(pd.DataFrame(raw),TAB/f'decomposition_profiles_{stage}.tsv.gz',float_format='%.10g')
    z=d[(d.feature=='TM')&(d.series==stage)&d.group.isin(GROUPS)]
    print(z.pivot(index=['group','effect'],columns='component',values='value')[SCORES].round(3).to_string(),flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('stage',choices=['lab','He','verify'])
    mode=p.parse_args().stage
    if mode=='verify':exercise()
    else:main(mode)
