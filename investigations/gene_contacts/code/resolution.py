# investigations/gene_contacts/code/resolution.py
"""Within-gene and between-gene transfer from the same assayed windows."""
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from inputs import TARGET,TRACK,CONT,read,save
from residuals import features,GENE,EARLY
from similarity import counts
from strength import interval
from rna import SAMPLES

SEPP=['P7_gc','P14_gc','adult_gc']
OTHER=['P7_other','P14_other','adult_other']
ZHAO=['ac10','ac14','ac20']
HIST=['c_adult_ac','c_adult_atac','c_adult_ub']
SHIFTS=['d_adult_ac','d_adult_atac','d_adult_ub']
TARGETS=['T','F','H','M']


def prepare():
    d=read(TARGET/'grid.parquet')
    s=read(TARGET/'states.parquet')
    h=read(TARGET/'external.parquet')
    r=read(TARGET/'rna_5kb.parquet')
    for t in [h,s,r]:
        assert d[['chrom','gene','start']].equals(t[['chrom','gene','start']])
    assert h.gene_id.equals(s.gene_id)
    lib=read(CONT/'results/rna_bin_libraries.tsv')
    assert lib['sample'].to_list()==SAMPLES
    # Use fixed size factors already estimated over 25 kb bins for these same BAMs.
    cpm=r[SAMPLES].to_numpy()*1e6/lib.effective.to_numpy()
    ctrl=cpm[:,:7].mean(1)
    mut=cpm[:,7:].mean(1)
    y=counts(d)
    x=s[['chrom','gene','start',*GENE,*HIST,*SHIFTS]].join(h[ZHAO+SEPP+OTHER])
    x['RNA']=np.log2(.1+ctrl)
    x['RNA_diff']=np.log2(.1+mut)-x.RNA
    x['RNA_total']=r[SAMPLES].sum(axis=1)
    x['RNA_c']=r[SAMPLES[:7]].sum(axis=1)
    x['rna_exact']=s.rna_exact
    x['names_match']=h.symbol_match
    features(d,x,'P',range(4))
    for k in TARGETS:
        a=y[k][:,4:]-y[k][:,:4]
        x[k+'1']=(a[:,0]+a[:,2])/2
        x[k+'2']=(a[:,1]+a[:,3])/2
    print('RNA control counts pooled, quantiles',np.quantile(x.RNA_c,[0,.1,.25,.5,.75,.9,1]),flush=True)
    print('Zero counts', (x.RNA_total==0).sum(),'zero in controls',(x.RNA_c==0).sum(),flush=True)
    x['bin_count']=x.groupby('gene').gene.transform('size')
    x=x[x.bin_count.ge(6)&x.adult_gc.notna()].reset_index(drop=True)
    assert x.groupby('gene').size().min()>=6 and np.isfinite(x.drop(columns='chrom').to_numpy(float)).all()
    x['cc']=x.chrom.str[3:].astype(int)
    save(x,'scale_input.parquet')
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'sources_scale.tsv')
    return x

def models():
    basic=GENE+EARLY
    h=HIST
    normal=ZHAO+SEPP+OTHER
    activity=['d_adult_ac','d_adult_atac','RNA_diff']
    std=normal+['RNA']+h
    use={'shape':GENE,'P12':basic}
    for key,extra in {'external_ac':ZHAO,'external_ac10':['ac10'],'external_ac20':['ac20'],
                      'granule':SEPP,'other':OTHER,'external':normal,'lab_ac':['c_adult_ac'],
                      'lab_RNA':['RNA'],'lab_ub':['c_adult_ub'],'normal':std,
                      'normal_plus_U':std+['d_adult_ub'],'normal_plus_A':std+activity,
                      'full':std+activity+['d_adult_ub']}.items():
        use[key]=basic+extra+[c+'_sq' for c in extra]
    return use


def project(x,design,y,chrom,w):
    """Training weights standardized to the training mean. Q² uses test weights."""
    a=np.column_stack([np.ones(len(x)),x,y])
    parts=np.stack([a[chrom==k].T@(a[chrom==k]*w[chrom==k,None]) for k in range(1,20)])
    gram=parts.sum(axis=0)
    predictions={k:np.zeros_like(y) for k in design}
    for i,mom in enumerate(parts):
        train=gram-mom
        test=(chrom==i+1)
        base=train[0,1:]/train[0,0]
        cov=train[1:,1:]/train[0,0]-np.outer(base,base)
        p=x.shape[1]
        for key,idx in design.items():
            j=idx[np.diag(cov)[idx]>1.e-10]
            a=cov[np.ix_(j,j)]
            b=np.linalg.solve(a+.02*np.diag(np.diag(a)),cov[j,p:])
            predictions[key][test]=(x[test][:,j]-base[j])@b+base[p:]
            # Direct check with a separately standardized fit and weighted loss.
            if i==0:
                sc=StandardScaler().fit(x[~test][:,j],sample_weight=w[~test])
                r=Ridge(alpha=.02*w[~test].sum(),solver='cholesky')
                r.fit(sc.transform(x[~test][:,j]),y[~test],sample_weight=w[~test])
                np.testing.assert_allclose(r.predict(sc.transform(x[test][:,j])),predictions[key][test],atol=1.e-6)
    return predictions


def metrics(region,level,mode,obs,pred,chrid,w,ngenes,names):
    cases=[('raw',k,k) for k in pred]
    cases += [('normal','normal_plus_U','U_first'),('normal_plus_A','full','U_last'),
              ('normal_plus_U','full','A_last'),('normal','normal_plus_A','A_first'),
              ('granule','external','extra_external'),('external_ac','external','extra_RNA'),
              ('lab_RNA','lab_ac','ac_over_RNA'),('external_ac10','external_ac20','later_over_earlier')]
    cases += [('P12',k,k+'_added') for k in ['granule','other','external_ac','lab_RNA','lab_ac','external','normal']]
    results=[]; blockrows=[]
    for i,name in enumerate(names):
        y=obs[:,i]
        def sums(z):
            return np.bincount(chrid,weights=w*z,minlength=20)[1:]
        scale=sums((y-np.average(y,weights=w))**2)
        losses={k:sums((a[:,i]-y)**2) for k,a in pred.items()}
        losses['raw']=scale
        assert scale.min()>0
        for l,h,k in cases:
            d=losses[l]-losses[h]
            tests=np.r_[d.sum()/scale.sum(),(d.sum()-d)/(scale.sum()-scale)]
            cols=[region,level,mode,len(y),ngenes,name,k,l,h]
            results.append([*cols,*interval(tests)])
        for k,parts in losses.items():
            for j,b in enumerate(parts):
                blockrows.append([region,level,mode,name,k,j+1,b,scale[j]])
    return results,blockrows


def evaluate(t,label):
    settings=models()
    cols=sorted(set(sum(settings.values(),[])))
    obs=t.copy()
    for k in cols:
        if k.endswith('_sq'):
            obs[k]=obs[k[:-3]]**2
    names=[m+str(i) for m in TARGETS for i in (1,2)]
    g=obs.groupby('gene',sort=False)
    mean=g[cols+names+['cc']].mean()
    assert g.cc.nunique().eq(1).all()
    dev=obs[cols+names]-g[cols+names].transform('mean')
    dev['cc']=obs.cc
    ngenes=len(mean)
    by=1./g.gene.transform('size').to_numpy()
    np.testing.assert_allclose(np.sum(by),ngenes,atol=1.e-6)
    ix={k:np.array([cols.index(j) for j in lst]) for k,lst in settings.items()}
    q=[]; blocks=[]
    for level,z,weight,w in [('between',mean,'gene',np.ones(ngenes)),
                               ('between',mean,'bin',g.size().to_numpy(float)),
                               ('within',dev,'gene',by),('within',dev,'bin',np.ones(len(dev)))]:
        ma=z[cols].to_numpy('f8')
        r=z[names].to_numpy('f8')
        ch=z.cc.to_numpy(int)
        assert np.isfinite(ma).all() and np.isfinite(r).all()
        # Predict each outcome in one batch with coefficients fitted to the *other*
        # batch on the other 18 chromosomes. Features contain no adult evoC calls.
        flip=np.arange(len(names))^1
        pred=project(ma,ix,r[:,flip],ch,w)
        a,b=metrics(label,level,weight,r,pred,ch,w,ngenes,names)
        if level=='within':
            np.testing.assert_allclose(pred['granule'],pred['P12'],atol=1e-8)
        q.extend(a); blocks.extend(b)
    return q,blocks


def main():
    x=prepare()
    results=[]; blocks=[]
    raw=x.RNA_c.ge(50)
    within=x[raw].copy()
    within=within[within.groupby('gene').gene.transform('size')>=6]
    for label,d in [('all',x),('long',x[x.bin_count.ge(20)]),('high',within),
                    ('strict',x[x.rna_exact&x.names_match])]:
        assert d.groupby('gene').gene.transform('size').min()>=6
        print(label,len(d),'bins',d.gene.nunique(),'genes',flush=True)
        q,b=evaluate(d.reset_index(drop=True),label)
        results.extend(q); blocks.extend(b)
    keys=['scope','level','weight']
    lab=keys+['units','genes','outcome','test','before','after','score','lo','hi']
    tab=pd.DataFrame(results,columns=lab)
    save(tab,'scale_q2.tsv')
    save(pd.DataFrame(blocks,columns=keys+['outcome','predictor','chr','sse','sst']),'scale_blocks.tsv.gz')
    save(pd.DataFrame([[name,','.join(cols)] for name,cols in models().items()],columns=['set','features']),'scale_terms.tsv')
    print(tab.query("scope=='all' and weight=='gene' and outcome in ('T1','T2','F1','F2')").pivot(
        index='test',columns=['level','outcome'],values='score').round(4).to_string())


if __name__=='__main__':
    main()
