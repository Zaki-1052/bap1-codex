# investigations/architecture/code/contact.py
"""Matched genomic pair comparisons for the Tan, Chd4 and lab contact matrices."""
from maturation import *
import time
from scipy.optimize import nnls
CHD=[f'{g}Rep{i}' for g in ['wt','ko'] for i in [1,2,3]]
EXTERNAL=['B0','B7','B14','B21','B28','B56','B175','old','B637','B14L','B14H','B56L','B56H','F14','F56',
          'D','Astm','Oligm','MLIm','PC2m','Asty','MLIy','PC1y']
def packed(label,balanced=False):
    if label in LIB:
        with np.load(W/(label+'.npz')) as f:
            return f['balanced' if balanced else 'raw']
    if label in CHD:
        return np.load(W/(label+'.npy'))
    keys={'B14':['B14L','B14H'],'B56':['B56L','B56H'],'F14':['F14L','F14H'],'F56':['F56L','F56H'],
          'old':['B365','B385','B637'],'D':['D64','D84']}
    with np.load(W/'pooled.npz') as f:return sum(f[k] for k in keys.get(label,[label]))
def edges(d,channel):
    codes=d.chrom.str.removeprefix('chr').astype(int).to_numpy()-1
    pos=d.center.to_numpy()//SIZE
    i,j=np.triu_indices(len(codes),1)
    delta=pos[j]-pos[i]
    cis=codes[i]==codes[j]
    use={'trans':~cis,'near':cis&(delta>=2)&(delta<10),'ultra':cis&(delta>=10)}[channel]
    i=i[use];j=j[use]
    block=codes[i]*200+(codes[j] if channel=='trans' else delta[use])
    large=np.bincount(block)[block]>=12
    i=i[large];j=j[large]
    strata=np.unique(block[large],return_inverse=True)[1]
    bins=d.index.to_numpy()
    assert (bins[j]>bins[i]).all()
    ids=bins[j]*(bins[j]+1)//2+bins[i]
    return i,j,strata,ids,codes
def normalize(i,j,strata,values,n,tol=1e-5,maxit=400):
    # Undirected endpoint shares and stratum totals. Re-scale each edge by
    # both endpoints, then exactly restore each stratum's observed sum.
    def margin(x):return np.bincount(i,x,minlength=n)+np.bincount(j,x,minlength=n)
    target=margin(values)
    active=target>0
    assert (np.bincount(i,minlength=n)+np.bincount(j,minlength=n)>0).sum()==active.sum()
    total=np.bincount(strata,values)
    assert (total>0).all()
    E=(total/np.bincount(strata))[strata]
    for step in range(maxit):
        current=margin(E)
        q=np.ones(n)
        q[active]=target[active]/current[active]
        err=np.abs(q-1).max()
        if err<tol:break
        q=np.sqrt(q)
        E*=q[i]*q[j]
        E*=(total/np.bincount(strata,E))[strata]
    else:
        raise ArithmeticError(('margin convergence',step,err))
    assert np.allclose(np.bincount(strata,E),total,rtol=tol)
    return (values/E-1),[step,err,E.min(),np.median(E),E.max(),np.mean(values==0),values.sum()]
def hub(subsets,d):
    # Aggregate all usable trans contacts to chromosomes, estimate chromosomal
    # availability from all 171 interchromosomal pairs, then evaluate chr7.
    l,r=np.triu_indices(19,1)
    hit=(l==6)&np.isin(r,[10,16,18]) | (r==6)&np.isin(l,[3,4])
    assert hit.sum()==5
    rows=[];summ=[]
    for label in subsets:
        for mask in ['common','all']:
            keep=np.zeros(N,bool)
            if mask=='all':keep=AUT
            else:keep[d.index]=True
            maps=full(packed(label))*keep[:,None]*keep[None,:]
            strength=np.add.reduceat(np.add.reduceat(maps,OFF[:20],axis=0),OFF[:20],axis=1)[:19,:19]
            y=strength[l,r]
            value,diag=normalize(l,r,np.zeros_like(l),y,19)
            log=np.log2(1+value)
            for a,b,count,z0,m in zip(l,r,y,log,hit):
                rows.append([label,mask,a+1,b+1,count,z0,m])
            summ.append([label,mask,log[hit].mean(),y[hit].sum()/y[(l==6)|(r==6)].sum(),(log[hit].mean()-log[((l==6)|(r==6))&~hit].mean())])
    write(pd.DataFrame(rows,columns=['sample','mask','c1','c2','counts','log2_OE','hub']),'hub_values.tsv')
    dat=pd.DataFrame(summ,columns=['sample','mask','mean','fraction','diff'])
    write(dat,'hub_summary.tsv')
    ans=[]
    for mask,q in dat.groupby('mask'):
        for score in ('mean','fraction','diff'):
            vals=q.set_index('sample')[score]
            v=vals[LIB].to_numpy()
            for k,c in CON.items():
                ans.append(dict(mask=mask,score=score,contrast=k,**welch(np.split(v,4),c),perm=exact(v,k),
                                normal=vals.B56-vals.B14,hybrid=vals.F56-vals.F14))
            if set(CHD).issubset(vals.index):
                ans.append(dict(mask=mask,score=score,contrast='Chd4',**welch(np.split(vals[CHD].to_numpy(),2),[-1,1])))
    write(pd.DataFrame(ans),'hub_effects.tsv')
def calc(channel,d,labels,version):
    i,j,s,ids,codes=edges(d,channel)
    vals=[];qc=[]
    # Store per-channel results atomically. Each row contains one retained
    # sparse upper triangle, in the deterministic order from edges().
    for label in labels:
        start=time.time()
        raw=packed(label,version=='balanced')
        v,checks=normalize(i,j,s,raw[ids].astype(float),len(d))
        qc.append([channel,version,label,len(i),*checks])
        print(channel,version,label,len(i),checks,round(time.time()-start,1))
        vals.append(v.astype('f'))
    return np.stack(vals).T,qc

def aggregate(M,cols,ci,cj):
    # Summarize cross-products within chromosome pair before inference.
    # Enables deletion of all edges incident on a chromosome.
    p=ci*19+cj
    keys=np.unique(p)
    gram=[]
    for key in keys:
        x=M[p==key].astype(float)
        x=np.column_stack([x,np.ones(len(x))])
        gram.append(x.T@x)
    return np.array(gram),keys
def combine(gram,labels,cov=()):
    # Partial cross-products, controlling the intercept and (optional) axes.
    G=gram.sum(0)
    C=G[:-1,:-1]-np.outer(G[:-1,-1],G[-1,:-1])/G[-1,-1]
    if len(cov):
        X=np.column_stack(cov)
        C=C-C@X@np.linalg.pinv(X.T@C@X)@X.T@C
    return C/G[-1,-1]
def analyze(gram,keys,labels,channel,version):
    x=dict(zip(labels,np.eye(len(labels))))
    axes={'mature':x['B56']-x['B14'],'neonatal':x['B14']-x['B0'],'pre14':x['B14']-x['B7'],
          'early':x['B21']-x['B14'],'late':x['B56']-x['B21'],'post28':x['B56']-x['B28'],
          'aged':x['old']-x['B56'],'post56':x['B175']-x['B56'],'lifelong':x['old']-x['B0'],
          'F_age':x['F56']-x['F14'],'diverse':x['D']-x['B14'],'lowXA':x['B56L']-x['B14L'],
          'highXA':x['B56H']-x['B14H']}
    for label in ['Astm','Oligm','MLIm','PC2m']:
        axes[label]=x[label]-x['B56']
    for label in ['Asty','MLIy','PC1y']:
        axes[label]=x[label]-x['B14']
    base=x['B14']+x['B56']
    other=[x[k]-.5*base for k in ['Astm','Oligm','MLIm','PC2m']]
    Y=np.stack([x[k] for k in LIB])
    Y=Y.reshape(4,3,-1)
    avg=Y.mean(axis=1)
    eff={k:c@avg for k,c in CON.items()}
    chd=all(k in x for k in CHD)
    if chd:
        Z=np.stack([x[k] for k in CHD]).reshape(2,3,-1)
        eff['Chd4']=Z[1].mean(0)-Z[0].mean(0)
    summary=[]; lib=[]; agreement=[]
    for model,cov in [('plain',[]),('baseline',[base]),('composition',[base,*other])]:
        G=combine(gram,labels,cov)
        loo=np.array([combine(gram[(keys//19!=c)&(keys%19!=c)],labels,cov) for c in range(19)])
        for name,u in axes.items():
            if model!='plain' and name not in ['mature','F_age','lowXA','highXA']: continue
            den=u@G@u
            b=G@u/den
            ids=dict(channel=channel,version=version,model=model,axis=name)
            lib.append(ids|dict(zip(labels,b)))
            for k,v in eff.items():
                nums=Z if k=='Chd4' else Y
                c=np.array([-1,1]) if k=='Chd4' else CON[k]
                proj=nums@b
                stat=welch(proj,c)
                repvar=np.mean(np.sum(((nums-nums.mean(axis=1,keepdims=True))@G)*(nums-nums.mean(axis=1,keepdims=True)),axis=2),axis=1)/2
                power=v@G@v
                adjusted=power-repvar@(c*c)
                blocks=(loo@u)@v/((loo@u)@u)
                stat.update(ids)
                stat.update(contrast=k,pairs=int(gram[:,-1,-1].sum()),x_sd=np.sqrt(den),y_sd=np.sqrt(power),
                            r=(u@G@v)/np.sqrt(den*power),signal=adjusted,aligned=(u@G@v)**2/den,
                            leave_chr_min=blocks.min(),leave_chr_max=blocks.max(),perm=exact(proj.ravel(),k))
                summary.append(stat)
        for k,v in (eff|axes).items():
            for l,w in (eff|axes).items():
                agreement.append([channel,version,model,k,l,v@G@w/np.sqrt((v@G@v)*(w@G@w)),v@G@w])
    return pd.DataFrame(summary),pd.DataFrame(lib),pd.DataFrame(agreement,columns=['channel','version','model','x','y','r','covariance'])
def run(stage):
    d,b=load()
    labels=EXTERNAL+LIB+(CHD if stage=='full' else [])
    hub(labels,d)
    summary=[];lib=[];agreement=[];diag=[]
    for ch in ['near','ultra','trans']:
        i,j,_,_,codes=edges(d,ch)
        # Reuse the identical external reference for both lab versions.
        ref,logs=calc(ch,d,EXTERNAL,'external')
        diag.extend(logs)
        for version in ['raw','balanced']:
            vals,logs=calc(ch,d,labels[len(EXTERNAL):],version)
            diag.extend(logs)
            gram,keys=aggregate(np.column_stack([ref,vals]),labels,codes[i],codes[j])
            np.savez_compressed(OUT/f'gram_{ch}_{version}.npz',gram=gram,keys=keys,labels=labels)
            q,v,h=analyze(gram,keys,labels,ch,version)
            summary.append(q);lib.append(v);agreement.append(h)
            write(pd.concat(summary),'edge_effects.tsv')
            write(pd.concat(lib),'edge_projections.tsv')
            write(pd.concat(agreement),'edge_correlations.tsv')
            write(pd.DataFrame(diag,columns=['channel','version','sample','n','iter','error','min_E','median_E','max_E','zero','total']),'edge_qc.tsv')
if __name__=='__main__':run(sys.argv[1])
