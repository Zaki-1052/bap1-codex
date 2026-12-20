# investigations/gene_contacts/code/scale_change.py
"""Is the change in a normal DNA difference consistent across spatial scales?"""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from inputs import read,save,ROOT,TARGET,TRACK
from strength import interval

IDS=['chrom','start','gene']
DAYS={'P12':0,'adult':8}
MARKS=['H','F','T','M','S']
RANKINGS=['ac20','ac14','ac10','P21ratio','P21_IP','P21_input','P7ratio','P7_input','c_adult_ac']

def materials():
    info=read(ROOT/'investigations/acquisition/results/libraries.tsv')
    assert info.offset.tolist()==list(range(16))
    assert info.stage.tolist()==['P12']*8+['adult']*8
    assert info.condition.tolist()==(['control']*4+['mutant']*4)*2
    assert info.sex.tolist()==(['female']*2+['male']*2)*4
    assert info.batch.tolist()==[3]*8+[1,2]*4
    s=read(TARGET/'scale_input.parquet')
    z=read(TARGET/'secondary.parquet')
    assert s[IDS].equals(z[IDS])
    for age in ['P7','P21']:
        for which in ['IP','input']:
            k=age+'_'+which
            s[k]=np.log2(.01+z[k])
        s[age+'ratio']=s[age+'_IP']-s[age+'_input']
    d=read(TARGET/'grid.parquet')
    d=s[IDS].merge(d,how='left',on=IDS,validate='one_to_one')
    assert d[IDS].equals(s[IDS]) and len(s)==62567 and s.gene.nunique()==2922
    assert np.isfinite(s[RANKINGS]).all(axis=None)
    s['n']=d.n
    assert s.n.min()>=10
    chem={k:d[[k+str(i) for i in range(16)]].to_numpy('f8') for k in 'MHT'}
    chem['S']=chem['H']+chem['M']
    assert (chem['S']>0).all() and (chem['S']<=chem['T']+.0001).all()
    chem['F']=100*chem['H']/chem['S']
    for k,y in chem.items():
        assert np.isfinite(y).all() and np.min(y)>=0 and np.max(y)<=100.0001
        if k!='S':
            for i in range(2):
                np.testing.assert_allclose(s[k+str(i+1)],(y[:,12+i::2]-y[:,8+i:12:2]).mean(1),atol=1e-10)
    return s,chem,info

def balance(rows,score,share):
    """Separate rank contrasts and least-squares slopes. Each gene has the same mass."""
    x=rows[score].to_numpy()
    gid,g,n=np.unique(rows.gene,return_inverse=True,return_counts=True)
    assert n.min()>=6 and len(gid)>9
    means=np.bincount(g,weights=x)/n
    # Frozen row order breaks any exact cut ties. Do not orient completely tied genes.
    ranking=rows.groupby('gene')[score]
    whi=ranking.rank(method='first',ascending=False).to_numpy()<=n[g]//5
    wlo=ranking.rank(method='first',ascending=True).to_numpy()<=n[g]//5
    valid=ranking.transform('max').to_numpy()>ranking.transform('min').to_numpy()
    if not valid.all():
        raise ValueError('No within-gene ranking at a gene in '+score)
    assert not (whi&wlo).any()
    hi=np.zeros(len(gid),bool);lo=hi.copy()
    order=np.argsort(means,kind='stable')
    hi[order[-(len(means)//5):]]=True
    lo[order[:len(means)//5]]=True
    assert np.min(means[hi])>np.max(means[lo])
    last=hi|lo
    # The common comparison only uses genes in an extreme gene fifth, at both scales.
    i=last[g] if share else np.ones(len(x),bool)
    w=1/n[g]
    within=[(whi&i)/(n[g]//5)/np.sum(i*w),(wlo&i)/(n[g]//5)/np.sum(i*w)]
    between=[w*hi[g]/hi.sum(),w*lo[g]/lo.sum()]
    for a,b in (within,between):
        np.testing.assert_allclose([a.sum(),b.sum()],[1.,1.])
        assert x@a>x@b
    slopes={}
    for name,u in [('between',means[g]-means[last if share else np.ones(len(gid),bool)].mean()),
                   ('within',x-means[g])]:
        # An intercept shared across genes for the between test. Gene intercepts for within.
        m=w*i*u
        den=m@u
        assert den>0 and abs(m.sum())<1e-7
        slopes[name]=m/den
        np.testing.assert_allclose(slopes[name]@x,1.,atol=1e-8)
    return {'within':within,'between':between},slopes

def summary_samples(values):
    """A 16-vector of group scores, four pools per age and genotype."""
    y=values[:8]
    x=np.column_stack([np.ones(8),[0,0,1,1]*2,[0]*4+[1]*4])
    b=np.linalg.lstsq(x,y,rcond=None)[0]
    ve=np.dot(y-x@b,y-x@b)/5*np.linalg.inv(x.T@x)[2,2]
    d=values[12:]-values[8:12]
    va=np.var(d,ddof=1)/len(d)
    nu=(ve+va)**2/(ve**2/5+va**2/3)
    assert np.allclose(b[2],y[4:].mean()-y[:4].mean(),atol=1e-12)
    return {'P12':(b[2],ve,5),'adult':(d.mean(),va,3),'interaction':(d.mean()-b[2],va+ve,nu)}

def decomposition(chem):
    """Amount and share terms in H. Average all within-sex pairings for young pools."""
    out={}
    for age,i in DAYS.items():
        a,b=np.array([(c,m) for c in range(i,i+4) for m in range(i+4,i+8)
                      if (m-i-4)//2==(c-i)//2 and (i==0 or m==c+4)]).T
        s=chem['S'];f=chem['F']/100
        amount=(s[:,b]-s[:,a])*(f[:,b]+f[:,a])/2
        share=(f[:,b]-f[:,a])*(s[:,b]+s[:,a])/2
        np.testing.assert_allclose(amount+share,chem['H'][:,b]-chem['H'][:,a],atol=1e-10)
        out[age]=np.column_stack([amount.mean(1),share.mean(1)])
    out['interaction']=out['adult']-out['P12']
    return out

def bound(x,w):
    """Sharp range of w @ g(x) over monotone contractions g with relaxed intercept."""
    assert abs(w.sum())<1.e-9
    sel=w!=0
    j=np.argsort(x[sel])
    d=x[sel][j]
    survival=-np.cumsum(w[sel][j])[:-1]
    increments=survival*np.diff(d)
    low=np.minimum(increments,0).sum()
    high=np.maximum(increments,0).sum()
    np.testing.assert_allclose(high+low,x@w,atol=1.e-9)
    return low,high

def collect_profile(z,w,chrom,chem,terms,info,summaries,libraries,limits,bounded):
    # x contains the untransformed values at individual 5 kb bins for each library.
    ix=(w!=0)
    z=dict(z,bins=int(ix.sum()),genes=int(len(np.unique(z.pop('gene')[ix]))))
    for k,x in chem.items():
        scores=w@x
        out=summary_samples(scores)
        for sid,value in zip(info.sample_id,scores,strict=True):
            libraries.append({**z,'mark':k,'sample_id':sid,'level':value})
        contrasts={age:x[:,j+4:j+8].mean(1)-x[:,j:j+4].mean(1) for age,j in DAYS.items()}
        contrasts['interaction']=contrasts['adult']-contrasts['P12']
        for age,(estimate,var,df) in out.items():
            mean=w@contrasts[age]
            np.testing.assert_allclose(mean,estimate,atol=1e-8)
            extra={}
            if k=='H':
                a,f=w@terms[age]
                np.testing.assert_allclose(a+f,mean,atol=1e-8)
                extra={'amount':a,'composition':f}
            h=student.ppf(.975,df)*np.sqrt(var)
            summaries.append({**z,'mark':k,'stage':age,'estimate':mean,'sample_lo':mean-h,'sample_hi':mean+h,
                              'df':df,**extra})
        if not bounded or k not in ('H','F','T'):
            continue
        for age,j in DAYS.items():
            c=x[:,j:j+4]
            bounds=np.array([bound(c[:,i],w) for i in range(4)])
            pooled=bound(c.mean(1),w)
            observed=scores[j+4:j+8]
            # Test contrasts on each measured library, and separately on their mean profile.
            limits.append({**z,'mark':k,'stage':age,'control':scores[j:j+4].mean(),
                'mutant':observed.mean(),'mut_min':observed.min(),'mut_max':observed.max(),
                'pooled_low':pooled[0],'pooled_high':pooled[1],
                'min_low':bounds[:,0].min(),'max_high':bounds[:,1].max(),
                'low_mean':bounds[:,0].mean(),'high_mean':bounds[:,1].mean(),
                **{f'{tag}_{i+1}':val for tag,col in zip(['low','high'],bounds.T,strict=True) for i,val in enumerate(col)}})

def profile(t,key,shared):
    groups,slopes=balance(t,key,shared)
    out={}
    for level,(high,low) in groups.items():
        for s,w in [('high',high),('low',low),('contrast',high-low),('slope',slopes[level])]:
            out[(level,s)]=w
    for s in ['contrast','slope']:
        out[('within_minus_between',s)]=out['within',s]-out['between',s]
    return out

def display(tab,lim):
    t=tab.query("statistic=='contrast' and scope=='all' and mark in ['H','F','T']")
    print(t.pivot(index=['reference','scale','genes'],columns=['stage','mark'],values='estimate').round(4).to_string())
    print(tab.query("scope=='all' and reference=='ac20' and statistic in ['contrast','slope'] and mark=='H'").round(4).to_string(index=False))
    print(lim.query("scope=='all' and scale=='within' and stage=='adult' and mark=='H'").round(4).to_string(index=False))

def analyze():
    s,all_chem,info=materials()
    summary=[];libraries=[];limits=[];rows=[]
    specifications={'all':RANKINGS,'shared':['ac20','P21ratio'],'long':['ac20','P21ratio'],
                    'many_CGs':['ac20','P21ratio'],'interior':['ac20','P21ratio']}
    for name,scores in specifications.items():
        keep={'long':s.bin_count.ge(20),'many_CGs':s.n.ge(25),'interior':s.log_tss.ge(np.log(20000))}.get(name,s.n.ge(10))
        data=s[keep]
        data=data[data.groupby('gene').gene.transform('size')>=6]
        y={k:x[data.index] for k,x in all_chem.items()}
        terms=decomposition(y)
        ch=data.cc.to_numpy()
        assert len(np.unique(ch))==19
        for score in scores:
            labels=dict(scope=name,reference=score)
            print(labels,len(data),data.gene.nunique(),flush=True)
            modes=profile(data,score,name=='shared')
            for (level,stat),w in modes.items():
                z=dict(**labels,scale=level,statistic=stat,gene=data.gene.to_numpy())
                collect_profile(z,w,ch,y,terms,info,summary,libraries,limits,stat=='contrast' and level!='within_minus_between')
            if name=='all':
                rows.append(data[IDS].assign(reference=score,between=modes['between','contrast'],within=modes['within','contrast']))
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'scale_change_inputs.tsv')
    cols=pd.DataFrame(summary)
    lib=pd.DataFrame(libraries)
    lim=pd.DataFrame(limits)
    save(cols,'scale_change.tsv');save(lib,'scale_libraries.tsv.gz');save(lim,'scale_bounds.tsv')
    save(pd.concat(rows,ignore_index=True),'scale_weights.parquet')
    display(cols,lim)

if __name__=='__main__':
    analyze()
