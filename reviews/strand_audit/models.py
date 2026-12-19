# reviews/strand_audit/models.py
"""Regression from motif histograms, delete the same chromosome in both mice."""
from collect import np,pd,Q,K,A
from scipy.special import expit
from scipy import __version__ as scipy_version
from scipy.stats import t

profile=np.load(Q/'sequence/profiles.npz')
words=profile['words']
comp=profile['complement']
assert profile['styles'][-2:].tolist()==['forward','reverse']
features=['A','B','TM','D1']
raw=(profile['profiles'][-2]-profile['profiles'][-1])[:,[list(profile['labels']).index(q) for q in features]]
X=raw/raw.std(axis=0)
nt=words.astype('S8').view('S1').reshape(-1,8)
full=np.column_stack([((nt[:,i]==b)*1.-(nt[comp,i]==b)) for i in range(3) for b in [b'A',b'C',b'G']])
middle=np.arange(4096)//4%256
for k in [2,3]: assert np.ptp(X[:,k].reshape(4,256,4),axis=(0,2)).max()<1e-10
model_defs={'A':[0],'D1':[3],'joint':[0,1,2,3],'bases':[0,1,2,3],'central':[0,1]}
critical=t.ppf(.975,18)

def save(name,rows):
    pd.DataFrame(rows).to_csv('results/'+name+'.tsv',sep='\t',index=False)

def load():
    out={}
    for chromosome in A:
        with np.load(K/f'{chromosome}.agg.npz') as data:
            keys=list(data['columns'])
            for item in data:
                if item!='columns':out.setdefault(item,[]).append(data[item])
    return {k:{c:v for c,v in zip(keys,np.stack(x,axis=1))} for k,x in out.items()}

def design(weight,name):
    cols=model_defs[name]
    Z=X[:,cols].copy()
    if name=='bases': Z=np.column_stack([Z,full])
    if name=='central':
        mass=np.bincount(middle,weights=weight)
        for j in range(Z.shape[1]):
            avg=np.bincount(middle,weights=Z[:,j]*weight)/np.where(mass>0,mass,1.)
            Z[:,j]-=avg[middle]
    return np.column_stack([np.ones(len(Z)),Z])

def fit(w,y,name,logistic=False):
    z=design(w,name)
    if logistic:
        assert name!='central'
        beta=np.zeros(z.shape[1])
        for step in range(50):
            p=expit(z@beta)
            score=z.T@(y-w*p)
            if np.max(np.abs(score))<1.e-7: break
            beta+=np.linalg.solve((z.T*(w*p*(1-p)))@z,score)
        else: raise ValueError('No convergence')
    else:
        beta=100.*np.linalg.solve((z.T*w)@z,z.T@y)
    return beta[1:1+len(model_defs[name])]

def diagnostics(label,w):
    z=design(w,'bases')[:,1:]
    cov=np.cov(z.T,aweights=w,ddof=0)
    cor=cov/np.outer(np.sqrt(cov.diagonal()),np.sqrt(cov.diagonal()))
    v=np.diag(np.linalg.inv(cor[:4,:4]))
    vbase=np.diag(np.linalg.inv(cor))
    z6=design(w,'central')[:,1:]
    cv6=np.cov(z6.T,aweights=w,ddof=0)
    centered=1/np.diag(np.linalg.inv(cv6))
    for j,k in enumerate(features):
        yield dict(panel=label,score=k,SD=np.sqrt(cov[j,j]),VIF=v[j],VIF_bases=vbase[j],
                  remaining_sd_6mer_plus_other=np.sqrt(centered[j]) if j<2 else 0.,
                  **dict(zip(features,cor[j,:4])))

def prepare(dat,kind):
    for label,prefix in zip(['first','second'],['plus','minus'] if kind.startswith('single') else ['c','m']):
        if kind=='missing':
            yield dat['grid'],dat[prefix+'asym']
        elif 'odds' in kind:
            root=prefix+kind.split('_')[0] if prefix in ['c','m'] else prefix
            yield dat[root+'10']+dat[root+'01'],dat[root+'10']
        else:
            root=prefix+kind if prefix in ['c','m'] else prefix
            yield dat[root],dat[root+'diff']

def estimate(dat,kind,name):
    coef=[]
    for w,y in prepare(dat,kind):
        # Leave-one-chromosome-out fits and the complete estimate.
        ww=w.sum(0)
        yy=y.sum(0)
        coef.append(np.array([fit(ww-a,yy-b,name,'odds' in kind) for a,b in zip([0,*w],[0,*y])]))
    b,a=coef if kind.startswith('single') else coef[::-1]
    return a,b,b-a

def report(info,b):
    est=b[0]
    se=np.std(b[1:])*np.sqrt(18)
    return dict(**info,estimate=est,se=se,lo=est-critical*se,hi=est+critical*se,
                omit_min=min(b[1:]),omit_max=max(b[1:]))

def main():
    print('scipy',scipy_version)
    print('scaling from standardized strand differences',features,raw.std(axis=0))
    data=load()
    diag=list(diagnostics('uniform',np.ones(4096)))
    details=[]
    out=[]
    omitted=[]
    stored={}
    for label,dat in data.items():
        batch,group=label.split('_',1)
        totals={k:d.sum() for k,d in dat.items()}
        details.append(dict(pair=batch,group=group,**totals))
        if group=='gain':
            for tag in ['cboth','mboth','grid']:
                diag.extend(diagnostics(label+'_'+tag,dat[tag].sum(0)))
        print(label,totals['cboth'],totals['mboth'])
        for kind in ['both','both_odds','one','one_odds','single','single_odds','missing']:
            for name,idx in model_defs.items():
                if 'odds' in kind and name=='central': continue
                if group not in ['gain','matched'] and name not in ['A','joint']: continue
                if kind in ['one','one_odds','single_odds'] and name not in ['A','joint']: continue
                first,second,diff=estimate(dat,kind,name)
                for j,k in enumerate(idx):
                    info=dict(pair=batch,group=group,measurement=kind,model=name,score=features[k])
                    out.append(dict(**report(info,diff[:,j]),first=first[0,j],second=second[0,j]))
                    stored[(batch,group,kind,name,features[k])]=diff[:,j]
                    if group in ['gain','matched']:
                        omitted.append(dict(**info,**dict(zip(A,diff[1:,j]))))
    save('components',details)
    save('correlations',diag)
    save('effects',out)
    save('delete_chromosome',omitted)
    contrasts=[]
    for key,v in stored.items():
        b,g,kind,model,score=key
        if b!='1' or g!='gain':continue
        pair2=stored[('2',g,*key[2:])]
        null1=stored[('1','matched',*key[2:])]
        null2=stored[('2','matched',*key[2:])]
        for name,c in [('mean',(v+pair2)/2),('gain_matched_mean',(v+pair2-null1-null2)/2),
                       ('pair1_gain_matched',v-null1),('pair2_gain_matched',pair2-null2)]:
            contrasts.append(report(dict(contrast=name,measurement=kind,model=model,score=score),c))
    save('contrasts',contrasts)
if __name__=='__main__':main()
