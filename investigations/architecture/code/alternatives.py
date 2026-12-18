# investigations/architecture/code/alternatives.py
"""Cross-validated projections of bulk genotype shifts onto reference axes."""
from contact import *
from scipy.optimize import nnls

def predict(G,axes,v,positive):
    # Fit using small cross-product matrices rather than loading the pixel
    # arrays repeatedly. Convert the PSD system to an equivalent NNLS.
    X=np.stack(list(axes.values()),axis=1)
    A=X.T@G@X
    b=X.T@G@v
    if positive:
        t=np.linalg.cholesky(A)
        coeff=nnls(t.T,np.linalg.solve(t,b))[0]
    else:coeff=np.linalg.solve(A,b)
    return X@coeff,coeff

def estimate(gram,keys,labels,mode):
    x=dict(zip(labels,np.eye(len(labels))))
    Y=np.stack([x[k] for k in LIB]).reshape(4,3,-1)
    mu=Y.mean(1)
    rows=[];coef=[]
    # Intercept estimated on training data, never on the test chromosome.
    def moments(h):
        return h[:-1,:-1]-np.outer(h[:-1,-1],h[-1,:-1])/h[-1,-1]
    def null_train(h):
        return h[:-1,-1]/h[-1,-1]
    whole=gram.sum(0)
    trn=[];tst=[]
    for k in range(19):
        hit=((keys//19==k).astype(float)+(keys%19==k))/2
        train=gram[hit==0].sum(0)
        test=(hit[:,None,None]*gram).sum(0)
        # A trans pair has two endpoints and contributes one half per fold.
        mean=null_train(train)
        T=np.row_stack([np.eye(len(mean)),-mean])
        trn.append(moments(train));tst.append(T.T@test@T)
    assert all(np.isfinite(g).all() for g in trn+tst)
    for contrast in ('controlAge','P13','adult','interaction'):
        v=CON[contrast]@mu
        denom=sum(v@g@v for g in tst)
        at=x['B14'] if contrast=='P13' else x['B56']
        non=['Asty','MLIy','PC1y'] if contrast=='P13' else ['Astm','Oligm','MLIm','PC2m']
        cell={k:x[k]-at for k in non}
        younger=['B0','B7'] if contrast=='P13' else ['B0','B7','B14','B21','B28']
        older=['B21','B28','B56'] if contrast=='P13' else ['B175','old','B637']
        if mode=='scores':older=[k for k in older if k in x]
        early={k:x[k]-at for k in younger}
        late={k:x[k]-at for k in older}
        static={'static':x['B14']+x['B56']}
        models={'normal':({'normal':x['B56']-x['B14']},False),
                'younger':(early,True),'older':(late,True),'non_granule':(cell,True),
                'younger_plus_non':(early|cell,True),'flexible_age':(early|late,False),
                'flexible_mix':(early|late|cell,False),'static':(static,False),
                'static_plus_age':(early|late|static,False),'static_plus_all':(early|late|cell|static,False)}
        for model,(basis,signed) in models.items():
            losses=[]
            for train,test in zip(trn,tst):
                pred,_=predict(train,basis,v,signed)
                losses.append((pred-v)@test@(pred-v))
            fitted,betas=predict(moments(whole),basis,v,signed)
            fit=1-(v-fitted)@moments(whole)@(v-fitted)/(v@moments(whole)@v)
            for k,beta in zip(basis,betas):coef.append([mode,contrast,model,k,beta])
            rows.append([mode,contrast,model,1-sum(losses)/denom,fit])
    return rows,coef
def run(stage):
    labels=EXTERNAL+LIB
    d,b=load()
    y=np.column_stack([d['raw_'+name] for name in EXTERNAL]+[b['raw_color']])
    assert y.shape[1]==len(labels) and np.isfinite(y).all()
    chrom=d.chrom.str.removeprefix('chr').astype(int).to_numpy()-1
    g,k=aggregate(y,labels,chrom,chrom)
    rows,coef=estimate(g,k,labels,'scores')
    if stage=='edges':
        for channel in ('near','ultra','trans'):
            with np.load(OUT/f'gram_{channel}_raw.npz') as q:
                ans,c=estimate(q['gram'],q['keys'],list(q['labels']),channel)
                rows+=ans;coef+=c
    res=pd.DataFrame(rows,columns=['measure','contrast','model','cv','fit'])
    print(res.pivot(index=['measure','contrast'],columns='model',values='cv').round(4).to_string())
    write(res,'alternatives.tsv')
    write(pd.DataFrame(coef,columns=['measure','contrast','model','axis','coefficient']),'alternative_coefs.tsv')
if __name__=='__main__':run(sys.argv[1])
