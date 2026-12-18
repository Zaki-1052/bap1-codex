# investigations/architecture/code/conditional.py
"""Explore which bulk readouts follow one another on the external grid."""
from omics import *
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.ensemble import HistGradientBoostingRegressor

def features():
    d,b=load()
    a=axes(d)
    rr=read('range_values.tsv.gz').set_index('idx').loc[d.index]
    for name in ('u10_near','u10_trans','trans_near','share','u10_local'):
        b[name]=rr[[s+'__'+name for s in LIB]].to_numpy()
    M=omics(d)
    e={}
    for mark,group in M.items():
        gr=by_group(group)
        avg=np.stack([v.mean(axis=1) for v in gr],axis=1)
        if len(gr)==4:e[mark]={k:avg@c for k,c in CON.items()}
        else:e[mark]={'adult':avg[:,1]-avg[:,0]}
        e[mark]['base']=avg[:,-2:].mean(axis=1)
        if len(gr)==4:e[mark]['P12avg']=avg[:,:2].mean(axis=1)
    for mark,y in b.items():
        e[mark]=effects(y)
        e[mark]['base']=y[:,6:].mean(axis=1)
        e[mark]['P12avg']=y[:,:6].mean(axis=1)
    return d,a,e,M,b

def crosspred(Y,X,chrom,model,alpha):
    labels=np.unique(chrom)
    pred=np.zeros(len(Y))
    for c in labels:
        te=chrom==c
        if model=='ridge':
            fit=make_pipeline(StandardScaler(),Ridge(alpha=alpha))
        else:
            fit=HistGradientBoostingRegressor(max_iter=80,max_leaf_nodes=7,min_samples_leaf=40,
                                              learning_rate=.07,l2_regularization=1,early_stopping=False,random_state=3321)
        fit.fit(X[~te],Y[~te])
        pred[te]=fit.predict(X[te])
    return pred
def predictive(d,a,e):
    cols={'seq':np.column_stack([np.log(d.cpg),d.n100,d.n25,
        d.groupby('chrom').cpg.transform(lambda x:x.rolling(5,center=True,min_periods=1).mean())]),
          'reference':np.column_stack([a.mature,a.neonatal,a.aged,d.raw_B14+d.raw_B56,d.raw_F14+d.raw_F56,
                                       d.raw_Astm,d.raw_MLIm,d.raw_PC2m,d.raw_Oligm]),
          'pc':e['pc']['adult'],'range':e['u10_near']['adult'],'trans':e['trans_near']['adult'],
          'RNA':np.column_stack([e['RNA_sum']['base'],e['RNA_sum']['adult'],e['RNA_sub']['base'],e['RNA_sub']['adult']]),
          'chromatin':np.column_stack([e[k][j] for k in ['ac','ub','me3','atac','k36me2','k36me3'] for j in ['base','adult']]),
          'baselineHiC':np.column_stack([e[k][j] for k in ['pc','u10_near','trans_near'] for j in ['base','P12avg']])}
    rows=[];predictions={}
    ch=d.chrom.to_numpy()
    for target in ['hmc','fraction','total','RNA_sum']:
        y=e[target]['adult']
        assert all(np.isfinite(v).all() for v in cols.values())
        ok=np.isfinite(y)
        configs={'static':['seq','reference','baselineHiC'],'marks':['seq','reference','baselineHiC','chromatin']}
        if target!='RNA_sum':configs['full']=configs['marks']+['RNA']
        for label,baseline in configs.items():
            for model in ['ridge','tree']:
                if model=='tree' and (target in ('hmc','RNA_sum') or label=='marks'):continue
                for name,add in [('null',[]),('pc',['pc']),('range',['range']),('trans',['trans']),
                                 ('pc_trans',['pc','trans']),('all',['pc','range','trans'])]:
                    data=np.column_stack([cols[k] for k in baseline+add])
                    pred=crosspred(y[ok],data[ok],ch[ok],model,25)
                    err=(pred-y[ok])**2
                    if name=='null':loss=err.copy()
                    ss=(y[ok]-y[ok].mean())**2
                    q2=1-err.sum()/ss.sum()
                    pred_all=np.full(len(y),np.nan)
                    pred_all[ok]=pred
                    predictions['_'.join([target,label,model,name])]=pred_all
                    rows.append([target,label,model,name,len(y[ok]),q2,(loss-err).sum()/ss.sum()])
                    print(rows[-1])
        predictions[target]=y
    write(pd.DataFrame(rows,columns=['response','baseline','model','addition','bins','Q2','increment']),'predict.tsv')
    write(pd.DataFrame(predictions,index=d.index).reset_index(),'predictions.tsv.gz')
def simple(d,a,e,M,b):
    vars0=['pc','raw_color','transAB','u10_near','u10_trans','trans_near','share','hmc','mc','fraction','total','RNA_sum','RNA_sub','RNA_gene','ub','ac','me3','k36me2','atac']
    rows=[]
    for contrast in CON:
        x={k:e[k][contrast] for k in vars0 if contrast in e[k]}
        for k,val in x.items():
            for j,w in x.items():
                ok=np.isfinite(val)&np.isfinite(w)
                rows.append([contrast,k,j,ok.sum(),np.mean(z(val[ok])*z(w[ok])),rho(val[ok],w[ok])])
    write(pd.DataFrame(rows,columns=['contrast','x','y','n','pearson','spearman']),'correlations.tsv')
    x=a.mature.to_numpy()
    ctrl=covariates(d)['base']
    base=(d.raw_B56+d.raw_B14).to_numpy()/2
    alt=(d.raw_F56+d.raw_F14).to_numpy()/2
    def comp(mid):
        return z(np.column_stack([d['raw_'+label].to_numpy()-mid for label in ('Astm','MLIm','Oligm','PC2m')]))
    symmetric=np.column_stack([ctrl,comp(base)])
    altz=np.column_stack([ctrl,comp(alt)])
    independent=np.column_stack([ctrl,comp(d.raw_D.to_numpy())])
    other=np.column_stack([ctrl,comp(d.raw_B56.to_numpy())])
    rows=[]
    for v in vars0:
        groups=np.split(b[v],4,axis=1) if v in b else by_group(M[v])
        y=np.column_stack(groups)
        n=[r.shape[1] for r in groups]
        ok=np.isfinite(y).all(axis=1)
        for model,control in [('raw',None),('base',ctrl),('adult',other),('sym',symmetric),('hybrid',altz),('diverse',independent)]:
            Z=control[ok] if control is not None else None
            est=z(x[ok])
            xr=residual(est,Z); yr=residual(y[ok],Z)
            mv=np.column_stack([m.mean(axis=1) for m in np.split(yr,np.cumsum(n)[:-1],axis=1)])
            lib=np.split(slope(xr,yr),np.cumsum(n)[:-1])
            contrast=CON if len(n)==4 else {'adult':np.array([-1,1])}
            ch=chromstats(d.chrom.to_numpy()[ok],xr,mv@np.stack(list(contrast.values())).T)
            for j,(k,c) in enumerate(contrast.items()):
                rows.append(dict(assay=v,cov=model,contrast=k,sd_retained=xr.std(),n=ok.sum(),
                    r=np.mean(z(xr)*z(mv@c)),**welch(lib,c),**ch.iloc[j].to_dict()))
    write(pd.DataFrame(rows),'identity.tsv')
if __name__=='__main__':
    d,a,e,M,b=features()
    simple(d,a,e,M,b)
    predictive(d,a,e)
