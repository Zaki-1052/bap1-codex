# investigations/tet_reference/code/transfer.py
"""Contrasts using the same MM285 autosomal dyads, disjoint baseline and test controls."""
from genes import primary,gene_groups
from spatial import *
from scipy.stats import t

def assays(d):
    a={}
    for label in ['WT','KO','Hxd']:
        b=d[[f'{label}{i}_BS' for i in range(1,9)]].to_numpy(float)
        h=d[[f'{label}{i}_bACE' for i in range(1,9)]].to_numpy(float)
        for code,v in [('h',h),('m',b-h),('s',b)]:a[label+'_'+code]=100*v
    for label,j in [('EC',0),('EK',4),('AC',8),('AK',12)]:
        h=d[[f'lib{i}_h' for i in range(j,j+4)]].to_numpy(float)
        m=d[[f'lib{i}_m' for i in range(j,j+4)]].to_numpy(float)
        for code,v in [('h',h),('m',m),('s',m+h)]:a[label+'_'+code]=100*v
    return a

def effect(y,x,paired):
    d=y-x
    if paired:
        se=d.std(ddof=1)/np.sqrt(len(d));df=len(d)-1
    else:
        v=np.array([j.var(ddof=1)/len(j) for j in (x,y)])
        se=v.sum()**.5
        df=v.sum()**2/(v**2/(len(d)-1)).sum()
    half=t.ppf(.975,df)*se
    return d.mean(),d.mean()-half,d.mean()+half

def effects(values,columns,metadata,fold=None):
    out=[]
    for lab,control in [('Hxd','WT'),('KO','WT'),('AK','AC'),('EK','EC')]:
        for met in ['h','m','s']:
            sel=slice(None) if fold is None else slice(fold,None,2)
            x=values[control+'_'+met][sel];y=values[lab+'_'+met][sel]
            diff,lo,hi=effect(y,x,lab in ('AK','EK'))
            if lab=='EK' and fold is None:
                half=early_half(np.r_[x,y])
                lo,hi=diff-half,diff+half
            out.append(dict(**metadata,assay=lab,mark=met,ctrl=x.mean(),mut=y.mean(),effect=diff,lo=lo,hi=hi,**{f'ctrl{i}':v for i,v in enumerate(x)},**{f'mut{i}':v for i,v in enumerate(y)}))
    return out

def region_panel(d,a):
    g,_=primary()
    e=read(O/'elements.tsv.gz')
    rows=[]
    def report(mask,label):
        n=mask.sum()
        if n<30:return
        result={k:v[mask].mean(axis=0) for k,v in a.items()}
        rows.extend(effects(result,None,dict(group=label,n=n)))
    report(np.ones(len(d),bool),'all_sites')
    for name,sel in gene_groups(g):
        if not sel.any():continue
        report(overlap_mask(d,g[sel]),name)
    for name,sel in panels(e):
        if name not in ['atac_loss','atac_gain','gc_late','gc_early','frank_late','frank_early','pc_late','pc_both','pc_early']:continue
        h=e[sel]
        b=overlap_mask(d,h.assign(start=h.center-200,end=h.center+201))
        f=overlap_mask(d,h.assign(start=h.center-2000,end=h.center-500))|overlap_mask(d,h.assign(start=h.center+501,end=h.center+2001))
        report(b,name+'_core')
        report(f&~b,name+'_flank')
    out=pd.DataFrame(rows)
    write(out,O/'cortex_groups.tsv.gz')
    print(out.query("mark=='h'").pivot(index=['group','n'],columns='assay',values='effect').round(2).to_string())

def transfer(d,a):
    # Within training strata compare lower vs upper quintiles in one genotype
    # contrast. Test every genotype contrast on held-out samples.
    n=len(d)
    rows=[]
    checks=[]
    odd=[0,1]
    g,_=primary()
    long=overlap_mask(d,g[dict(gene_groups(g))['long_both']])
    for fold in odd:
        train={k:v[:,1-fold::2].mean(axis=1) for k,v in a.items()}
        strata={x:pd.qcut(train[x],q=8,labels=False,duplicates='drop') for x in ['WT_h','WT_s','AC_h','AC_s']}
        for subset,mask in [('all',np.ones(n,bool)),('long_both',long)]:
            for adj in ['none','h','full']:
                factor=np.zeros(n,int)
                if adj!='none':factor=8*strata['WT_h']+strata['AC_h']
                if adj=='full':
                    # Coarse sum categories, include distinct array designs.
                    factor=2*(9*factor+3*(strata['WT_s']//3)+(strata['AC_s']//3))+d.type.eq('I').to_numpy()
                for score in ['KO','Hxd','AK']:
                    control='AC' if score=='AK' else 'WT'
                    signal=train[score+'_h']-train[control+'_h']
                    order=np.lexsort((np.arange(n)[mask],signal[mask],factor[mask]))
                    ids=np.flatnonzero(mask)[order]
                    f=factor[ids]
                    edge=np.r_[0,1+np.flatnonzero(f[1:]!=f[:-1]),len(ids)]
                    block=np.diff(edge)
                    cut=np.repeat(block//5,block)
                    rank=np.arange(len(ids))-np.repeat(edge[:-1],block)
                    low=ids[rank<cut];high=ids[rank>=np.repeat(block,block)-cut]
                    assert len(low)==len(high) and np.array_equal(factor[low],factor[high])
                    metadata=dict(test_fold=fold,train_score=score,subset=subset,match=adj,n_each=len(low))
                    allvals=[]
                    for label,ix in [('loss',low),('gain',high)]:
                        values={k:v[ix].mean(axis=0) for k,v in a.items()}
                        allvals.append(values)
                        checks.append(dict(**metadata,selection=label,train_delta=signal[ix].mean(),**{k:train[k][ix].mean() for k in strata}))
                    values={k:allvals[0][k]-allvals[1][k] for k in a}
                    rows.extend(effects(values,None,metadata,fold))
    out=pd.DataFrame(rows)
    write(out,O/'cortex_transfer.tsv.gz')
    write(pd.DataFrame(checks),O/'cortex_balance.tsv')
    print(out.query("mark=='h'").pivot(index=['subset','test_fold','train_score','match','n_each'],columns='assay',values='effect').round(3).to_string())

if __name__=='__main__':
    d=pd.read_parquet(K/'mm285.parquet');a=assays(d)
    region_panel(d,a)
    transfer(d,a)
