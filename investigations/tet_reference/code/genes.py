# investigations/tet_reference/code/genes.py
"""Shared-gene comparisons with disjoint training dyads."""
from spatial import *
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler,PolynomialFeatures
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import cross_val_predict,LeaveOneGroupOut

def gene_groups(g):
    body=g.segment.eq('body')&g.clean.eq(True)
    usable=body&(g.n>=50)
    long=usable&(g.length>=100000)&(g.n>=100)
    shorter=usable&g.length.between(20000,99999)
    pc=(g.pc56>=10)&(g.pc56_min>=5)
    gc=(g.gc56>=10)
    measured=g.gc56.notna()&g.pc56.notna()
    yield 'all',usable
    yield 'long',long
    yield 'shorter',shorter
    for n,m in [('long',long),('shorter',shorter)]:
        for label,z in [('both',pc&gc),('pc',pc&~gc),('gc',gc&~pc),('neither',~gc&~pc)]:
            yield n+'_'+label,m&measured&z
    yield 'DMV',g.segment.eq('DMV')&(g.n>=5)&g.clean.eq(True)
    yield 'Hox',body&g.name.str.match('Hox[abcd]')&(g.n>=5)
    for key in ['Brd','Etv','Etv_up','other']:
        yield key,usable&g.panel.eq(key)
    for a,b in [('pc',pc),('gc',gc)]:
        yield a+'_expressed',usable&b
    yield 'shared_active',usable&measured&pc&gc

def primary():
    g=read(O/'gene_regions.tsv.gz',low_memory=False)
    d=pd.read_parquet(O/'common.parquet',filters=[('window','=','gene')]).set_index('id').sort_index()
    assert g.index.equals(d.index)
    return g.assign(n=d.n),d

def assess(d):
    s=stats(d)
    for k in STAGES+EV:
        s[k+'_r']=100*s[k+'_h']/s[k+'_s']
    for lab,a,b in [('pcDev','wt','p7'),('pcKO','tk','wt'),('baDev','aC','eC'),('baKO','aK','aC')]:
        s[lab+'_r']=s[a+'_r']-s[b+'_r']
    return s

def rho_ci(chrom,x,y):
    # Fixed ranks with bootstrap weights on chromosomes.
    a=np.column_stack([pd.Series(k).rank().to_numpy() for k in [x,y]])
    b=np.column_stack([a,a*a,a[:,0]*a[:,1],np.ones(len(a))])
    grouped=pd.DataFrame(b).groupby(chrom.to_numpy()).sum().reindex(AUTO,fill_value=0).to_numpy()
    wx=BOOT@grouped
    vals=(wx[:,:5]/wx[:,-1:]).T
    u,v,r,s,j=vals
    rho=(j-u*v)/np.sqrt((r-u*u)*(s-v*v))
    return np.quantile(rho,[.025,.975])

def summarize(g,s,groups,label):
    rows=[]
    cors=[]
    for group,mask in groups:
        z=s[mask]
        if len(z)<10:continue
        a=z.dropna()
        if len(a)<10:continue
        samples=intervals(a.assign(chrom=g.chrom)) if g.loc[a.index,'chrom'].nunique()>=10 else np.full((1,len(a.columns)),np.nan)
        lo,hi=np.quantile(samples,[.025,.975],axis=0)
        for j,k in enumerate(a.columns):
            rows.append(dict(panel=label,group=group,n_selected=len(z),n=len(a),term=k,mean=a[k].mean(),median=a[k].median(),lo=lo[j],hi=hi[j],positive=(a[k]>1e-6).sum(),negative=(a[k]<-1e-6).sum()))
        for met in ['m','h','s','r']:
            for f1,f2 in [('pcKO','baKO'),('pcDev','baDev'),('wt','aC')]:
                x,y=a[f1+'_'+met],a[f2+'_'+met]
                if x.nunique()<2 or y.nunique()<2:continue
                rho=spearmanr(x,y).statistic
                lo,hi=rho_ci(g.loc[a.index,'chrom'],x,y) if len(a)>40 and g.loc[a.index,'chrom'].nunique()>=10 else (np.nan,np.nan)
                cors.append(dict(panel=label,group=group,n=len(a),met=met,x=f1,y=f2,rho=rho,lo=lo,hi=hi,both_positive=((x>1e-6)&(y>1e-6)).sum(),both_negative=((x< -1e-6)&(y< -1e-6)).sum(),only_pc_positive=((x>1e-6)&(y< -1e-6)).sum(),only_ba_positive=((x< -1e-6)&(y>1e-6)).sum()))
    return pd.DataFrame(rows),pd.DataFrame(cors)

def split_values(g):
    halves=pd.read_parquet(K/'split.parquet')
    out=[]
    for k in [0,1]:
        d=halves.query('fold==@k').sort_values('id').set_index('id')
        assert d.index.equals(g.index)
        for j,i in enumerate(EV):
            for m in MET:
                # Independent pools between folds. Both sexes in each fold.
                d[i+'_'+m]=d[[f'lib{j*4+k}_{m}',f'lib{j*4+k+2}_{m}']].mean(axis=1)
        out.append(assess(d).assign(n=d.n))
    return out

def trajectories(g,d,test):
    shared=dict(gene_groups(g))['long_both']&(d.n>=35)&(test.n>=35)
    long=dict(gene_groups(g))['long']&(d.n>=35)&(test.n>=35)
    for base,keep in [('long',long),('active',shared)]:
        yield base+'_all',keep
        for lab in ['pc','ba']:
            z=(d[lab+'Dev_m']< -2)&(d[lab+'Dev_h']>2)
            yield base+'_'+lab+'_convert',keep&z
        yield base+'_both_convert',keep&(d.pcDev_m< -2)&(d.pcDev_h>2)&(d.baDev_m< -2)&(d.baDev_h>2)
        yield base+'_both_clear',keep&(d.pcDev_m< -2)&(d.pcDev_h< -2)&(d.baDev_m< -2)&(d.baDev_h< -2)
        yield base+'_pc_clear',keep&(d.pcDev_m< -2)&(d.pcDev_h< -2)
        yield base+'_ba_clear',keep&(d.baDev_m< -2)&(d.baDev_h< -2)
        yield base+'_pc_opposed',keep&(d.pcDev_m>=0)&(d.pcDev_h<=0)&(d.baDev_m< -2)&(d.baDev_h>2)
        yield base+'_both_s_stable',keep&(d.pcDev_s.abs()<5)&(d.baDev_s.abs()<5)
        for f in ['pc','ba']:
            q=d[f+'Dev_h'].loc[keep].quantile([.25,.75])
            for name,k in [('low',d[f+'Dev_h']<=q.iloc[0]),('high',d[f+'Dev_h']>=q.iloc[1])]:
                yield base+'_'+f+'_h_'+name,keep&k

def predict(g,train,test,fold):
    rows=[]
    for group in ['long','long_both','shared_active']:
        keep=dict(gene_groups(g))[group]&g.gc56.notna()&g.pc56.notna()&(train.n>=20)&(test.n>=20)&train.notna().all(axis=1)&test.notna().all(axis=1)
        chrom=g.chrom[keep]
        t=train[keep];v=test[keep]
        predictors=pd.DataFrame(dict(size=np.log(g.length[keep]),density=np.log(g.n[keep]/g.length[keep]),pc=np.log1p(g.pc56[keep]),gc=np.log1p(g.gc56[keep])))
        for key in ['wt_m','wt_h','p7_m','p7_h','aC_m','aC_h','eC_m','eC_h']:predictors[key]=t[key]
        for m in ['m','h','s','r']:
            x,y=v['pcKO_'+m],v['baKO_'+m]
            for recipe,features in [('expression',predictors.iloc[:,:4]),('state',predictors)]:
                for degree in [1,2]:
                    def pred(features,y):
                        model=make_pipeline(StandardScaler(),PolynomialFeatures(degree,include_bias=False),Ridge(alpha=20))
                        return cross_val_predict(model,features,y,groups=chrom,cv=LeaveOneGroupOut())
                    h=pred(features,y)
                    hx=pred(features,x)
                    r=pred(features.assign(pcKO=x),y)
                    loss=((h-y)**2).sum();sse=((y-y.mean())**2).sum()
                    rows.append(dict(group=group,n=len(y),test_fold=fold,recipe=recipe,degree=degree,mark=m,rho=spearmanr(x,y).statistic,resid_rho=spearmanr(x-hx,y-h).statistic,q2=1-loss/sse,added_q2=(loss-((r-y)**2).sum())/sse))
    return pd.DataFrame(rows)

if __name__=='__main__':
    g,d=primary()
    s=assess(d)
    results=[summarize(g,s,gene_groups(g),'primary')]
    alt=split_values(g)
    pred=[]
    for k in [0,1]:
        train,test=alt[1-k],alt[k]
        results.append(summarize(g,test.drop(columns='n'),trajectories(g,train,test),f'test_{k}'))
        pred.append(predict(g,train,test,k))
    for j,file in enumerate(['groups','correlations']):
        out=pd.concat([r[j] for r in results],ignore_index=True)
        write(out,O/f'gene_{file}.tsv.gz')
        if j==0:print(out.query("panel=='primary' and term in ['pcDev_h','baDev_h','pcKO_h','pcKO_m','baKO_h','baKO_m','pcKO_s','baKO_s']").pivot(index=['group','n'],columns='term',values='mean').round(2).to_string())
        else:print(out.query("panel=='primary' and x=='pcKO'").pivot(index=['group','n'],columns='met',values='rho').round(2).to_string())
    write(pd.concat(pred),O/'gene_predictions.tsv')
    show=(g.name.isin(['Itpr1','Gpr63','Grid2','Calb1','Hoxa1','Hoxa3','Pcp2'])|g.segment.eq('DMV'))
    write(pd.concat([g.loc[show,['chrom','start','end','name','segment','n','clean']],s.loc[show]],axis=1),O/'examples.tsv')
