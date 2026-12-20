# investigations/gene_contacts/code/similarity.py
"""Same-gene versus other-gene DNA similarity at equidistant targets with contact information."""
from inputs import TARGET,TEMP,AGES,SAMPLES,SIZE,AUTOS,save
import numpy as np
import pandas as pd
import sys
import subprocess
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import spearmanr, t as student

KEYS=['center','same','other']
THRESHOLDS=[1.,1.5,2.]
ARM=['same','other']
METRICS=['rho_same','rho_other','rho_gap','closer','error_same','error_other','error_gap',
         'scaled_cov','sd_same','sd_other','r_same','r_other','r_gap']
BASE=['population','assay','selection','condition','target','split']


def counts(d,prefix=''):
    out={}
    for term in 'MHT':
        a=d[[prefix+term+str(i) for i in range(8,16)]].to_numpy('f8')
        assert np.all((a>=0)&(a<=100.0001))
        out[term]=a
    s=out['M']+out['H']
    out['F']=np.divide(100*out['H'],s,out=np.full_like(s,np.nan),where=s>0)
    return out


def outcomes(data):
    """Changes from either batch and equal sex weights, evaluated in the opposite one."""
    out={}
    ok=np.logical_and.reduce([np.isfinite(a['F']).all(axis=1) for a in data])
    for key in data[0]:
        x=np.stack([a[key] for a in data],axis=1)
        dif=x[:,:,4:]-x[:,:,:4]
        out[key]=np.stack([dif[:,:,[0,2]].mean(2),dif[:,:,[1,3]].mean(2)],axis=2)
    return ok,out


def load(tag):
    if tag=='peak':
        t=pd.read_parquet(TARGET/'peak_contacts.parquet')
        ok,values=outcomes([counts(t,k+'_') for k in ['anchor','same','other']])
        assert t.focal.is_unique and t.partner.is_unique
        t['distance']=t.kb
    else:
        assert tag=='grid'
        t=pd.read_parquet(TARGET/'triples.parquet')
        z=pd.read_parquet(TARGET/'grid.parquet')
        z['bin']=z.start//SIZE
        k=pd.MultiIndex.from_frame(z[['chrom','bin']])
        assert k.is_unique
        ix=np.array([k.get_indexer(pd.MultiIndex.from_frame(t[['chrom',key]])) for key in KEYS])
        assert np.min(ix)>=0
        for i in range(3):
            assert np.array_equal(z.gene.to_numpy()[ix[i]],t.focal if i<2 else t.partner)
        q=counts(z)
        ok,values=outcomes([{name:x[j] for name,x in q.items()} for j in ix])
        assert ok.all()
        t['distance']=5*abs(t.center-t.same)
    t=t[ok].reset_index(drop=True)
    t['cc']=t.chrom.str[3:].astype(int)
    assert set(t.cc)==set(range(1,20)) and t.groupby('focal').cc.nunique().max()==1
    return t,{k:x[ok] for k,x in values.items()}


def preferences(t,assay):
    # Index axes are observation, age, library, side. No floor for the sign test.
    q=t[[f'{s}_{assay}_{j}' for s in SAMPLES for j in ARM]].to_numpy('f8')
    assert np.isfinite(q).all() and q.min()>=0
    return q.reshape(len(t),2,3,2)


def vote(x):
    a,b=x[...,0],x[...,1]
    return np.divide(a-b,a+b,out=np.zeros_like(a),where=(a+b)>0)


def eligibility(t,tag,q):
    yield 'all','all',np.ones(len(t),bool)
    v=vote(q.mean(axis=2))
    for i,age in enumerate(AGES):
        for sign,arm in [(1,'same'),(-1,'other')]:
            for bound in THRESHOLDS:
                ok=sign*v[:,i]>(bound-1)/(bound+1)
                yield age,f'{arm}_{bound:g}',ok
            unanimous=(sign*vote(q[:,i])>0).all(axis=1)
            yield age,f'{arm}_3of3',unanimous
            yield age,f'{arm}_repeat', (sign*v>0).all(axis=1)
            if tag=='grid':
                yield age,f'{arm}_inside15',(sign*v[:,i]>0)&t.inside15.to_numpy()
                yield age,f'{arm}_long',(sign*v[:,i]>0)&t.distance.ge(100).to_numpy()
            for j in range(3):
                yield age,f'{arm}_omit{j+1}', (sign*vote(np.delete(q[:,i],j,axis=1).mean(axis=1))>0)
        if tag=='grid':
            yield age,'inside15',t.inside15.to_numpy()


def weights(gene):
    # Within every reported set each represented focal gene has equal total mass.
    n=np.bincount(gene)
    return 1./n[gene]


def ranks(x,w):
    uniq,inv=np.unique(x,return_inverse=True)
    v=np.bincount(inv,weights=w)
    return ((np.cumsum(v)-.5*v)/v.sum())[inv]


def moment_matrix(z,w):
    x,y,a=z.T
    return np.column_stack([np.ones(len(x)),x,y,a,x*y,x*a,x*x,y*y,a*a])*w[:,None]


def collapsed(mat,c):
    by=np.stack([np.bincount(c,weights=x,minlength=20)[1:20] for x in mat.T],axis=1)
    full=by.sum(axis=0)
    used=by[:,0]>0
    return np.vstack([full,full-by[used]])


def cor(mat):
    q=(mat/mat[:,0,None]).T
    x=q[1:4]
    var=q[6:9]-x*x
    if var.min()<=0:
        raise ValueError('Empty variation in response')
    cov=q[4:6]-x[:1]*x[1:]
    r=cov/np.sqrt(var[:1]*var[1:])
    common=(cov[0]-cov[1])/np.sqrt(var[0]*(var[1]+var[2])/2)
    return r[0],r[1],r[0]-r[1],common,np.sqrt(var[1]),np.sqrt(var[2])


def estimate(z,c,w):
    # The main omission keeps ranks fixed; the exact-rank sensitivity recomputes below.
    rank=np.stack([ranks(x,w) for x in z.T],axis=1)
    r0,r1,r2,*_=cor(collapsed(moment_matrix(rank,w),c))
    a,b,gap,cv,s1,s2=cor(collapsed(moment_matrix(z,w),c))
    loss=np.abs(z[:,:1]-z[:,1:])
    win=np.sign(loss[:,1]-loss[:,0])/2+.5
    err=collapsed(np.column_stack([w,win*w,loss*w[:,None]]),c)
    win,x,y=(err[:,1:]/err[:,:1]).T
    return np.column_stack([r0,r1,r2,win,x,y,y-x,cv,s1,s2,a,b,gap])


def summarize(mats):
    v=np.stack(mats,axis=-1)
    if v.shape[-1]==2:
        v=np.concatenate([v,v.mean(2,keepdims=True)],axis=2)
    assert np.isfinite(v).all()
    n=len(v)-1
    width=student.ppf(.975,n-1)*np.sqrt(n-1)*v[1:].std(axis=0)
    return v[0],width


def benchmark(t,values,tag,assay):
    q=preferences(t,assay)
    yield_rows=[]
    contacts=[]
    difference=[]
    for age,condition,ok in eligibility(t,tag,q):
        if assay!='ice_area' and condition not in ['all','same_1','other_1','same_1.5','other_1.5','other_repeat']:
            continue
        genes=t.focal.to_numpy()[ok]
        c=t.cc.to_numpy()[ok]
        meta=[tag,assay,age,condition]
        s=[len(c),len(np.unique(genes)),len(np.unique(c))]
        if s[1]<40 or s[2]<10:
            contacts.append(meta+s+[False]+[np.nan]*10)
            continue
        w=weights(genes)
        a=q[ok]
        per=vote(a.mean(axis=2))
        details=[np.average(t.distance.to_numpy()[ok],weights=w)]
        for i in range(2):
            means=np.average(a[:,i].mean(axis=1),axis=0,weights=w)
            details.extend([np.average(np.sign(per[:,i])*.5+.5,weights=w),*means,means[0]/means[1]])
        if age!='all' and '_omit' in condition:
            j=int(condition[-1])-1
            h=vote(a[:,AGES.index(age),j])
            details.append(np.average(.5+.5*np.sign(h),weights=w))
        else:
            details.append(np.nan)
        assert len(details)==10
        contacts.append(meta+s+[True]+details)
        opts=['F','T'] if 'omit' in condition or assay!='ice_area' else ['F','T','H','M']
        for name in opts:
            d=values[name][ok]
            result=[]
            for j in [0,1]:
                z=np.column_stack([d[:,0,j],d[:,1:,1-j]])
                v=estimate(z,c,w)
                if tag=='peak':
                    np.testing.assert_allclose(v[0,:2],[spearmanr(z[:,0],x).statistic for x in z[:,1:].T],atol=1e-10)
                result.append(v)
            vals,hi=summarize(result)
            for idx,split in enumerate(['1_2','2_1','mean']):
                stats=dict()
                for k,key in enumerate(METRICS):
                    stats[key]=vals[k,idx]
                    stats[key+'_lo']=vals[k,idx]-hi[k,idx]
                    stats[key+'_hi']=vals[k,idx]+hi[k,idx]
                yield_rows.append({**dict(zip(BASE,meta+[name,split],strict=True)),**dict(zip(
                    ['triples','genes','chromosomes'],s,strict=True)),**stats})
            if assay=='ice_area' and s[2]==19:
                for k,lab in enumerate(['none',*AUTOS]):
                    difference.append(meta+[name,lab,*np.mean(result,axis=0)[k]])
    return (pd.DataFrame(yield_rows),pd.DataFrame(contacts,columns=BASE[:4]+['rows','genes','chromosomes',
        'supported','distance_kb','P13_same','P13_gene_oe','P13_other_oe','P13_ratio','adult_same',
        'adult_gene_oe','adult_other_oe','adult_ratio','held_same']),pd.DataFrame(difference,columns=BASE[:5]+['omit',*METRICS]))


def part(tag,assay):
    t,v=load(tag)
    data=benchmark(t,v,tag,assay)
    for k,t in enumerate(data):
        t.to_parquet(TEMP/f'{tag}_{assay}_{k}.parquet',index=False)
    print(tag,assay,len(data[0]),flush=True)


def run(args):
    subprocess.run([sys.executable,'-B','-u',__file__,*args],check=True)


def combine(jobs):
    groups=[]
    for j,key in enumerate(['estimates.tsv.gz','preference.tsv','omits.tsv.gz']):
        parts=[pd.read_parquet(TEMP/f'{tag}_{assay}_{j}.parquet') for tag,assay in jobs]
        out=pd.concat([p for p in parts if len(p)],ignore_index=True)
        save(out,key)
        groups.append(out)
    f,p,g=groups
    tab=f.query("assay=='ice_area' and split=='mean' and selection!='adult' and target in ['F','T']")
    assert not f.duplicated(BASE).any()
    print(tab[~tab.condition.str.contains('omit')][BASE[:5]+['triples','genes','rho_same','rho_other','rho_gap',
                    'rho_gap_lo','rho_gap_hi','closer','scaled_cov']].round(4).to_string(index=False))
    print(p.query("assay=='ice_area' and selection=='P13' and supported").round(3).to_string(index=False))
    print('observations',len(f),'unsupported subsets',len(p[~p.supported]))


if __name__=='__main__':
    jobs=[(tag,assay) for tag in ['grid','peak'] for assay in ['ice_area','raw_area','ice_one','raw_one']]
    if len(sys.argv)==3:
        part(*sys.argv[1:])
    else:
        if len(sys.argv)==1:
            with ThreadPoolExecutor(5) as ex:
                list(ex.map(run,jobs))
        combine(jobs)
