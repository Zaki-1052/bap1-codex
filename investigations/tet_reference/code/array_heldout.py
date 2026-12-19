# investigations/tet_reference/code/array_heldout.py
"""Split processed profiles on chips, remove unmatched HxD6 and the chip bridge HxD8.
Avoid relying on a new sample identity assignment.
"""
from transfer import *
from scipy.stats import t

def gradient(y,x,paired):
    if paired:
        delta=y-x
        half=t.ppf(.975,len(x)-1)*delta.std(ddof=1)/len(x)**.5
    else:
        v=np.array([a.var(ddof=1)/len(a) for a in (x,y)])
        df=v.sum()**2/(v**2/[len(x)-1,len(y)-1]).sum()
        half=t.ppf(.975,df)*v.sum()**.5
    b=y.mean()-x.mean()
    return b,b-half,b+half

def comparison(d,a):
    meta=read(O/'array_design.tsv')
    pairs=read(O/'array_label_check.tsv.gz')
    top=pairs.loc[pairs.groupby('processed').centered_r.idxmax()].copy()
    top['corroborated']=top.centered_r>.8
    assert set(top[~top.corroborated].processed)=={'Hxd6_BS','Hxd6_bACE'}
    link=top[top.corroborated].copy()
    link=link.merge(meta[['tag','chip','position']],left_on='raw',right_on='tag',validate='one_to_one')
    assert link.raw.str.split('_').str[0].str[:-1].equals(link.processed.str.split('_').str[0].str[:-1])
    link['half']=(link.processed.str.split('_').str[0].str[-1].astype(int)>4).astype(int)
    link=link[~link.processed.str.startswith("Hxd8_")].copy()
    assert not set(link[link.half==0].chip)&set(link[link.half==1].chip)
    write(link,O/'array_correspondence.tsv')
    rows=[]
    for fold in [0,1]:
        train={};test={}
        for key,v in a.items():
            label=key.split('_')[0]
            cols=np.arange(v.shape[1])
            half=(cols>=4).astype(int) if len(cols)==8 else cols%2
            kept=~np.isin(cols,[5,7]) if label=='Hxd' else np.ones(len(cols),bool)
            train[key]=v[:,(half!=fold)&kept].mean(axis=1)
            test[key]=v[:,(half==fold)&kept]
        for group,ctrl in [('Hxd','WT'),('KO','WT'),('AK','AC')]:
            signal=train[group+'_h']-train[ctrl+'_h']
            for match in ['none','controls','mean']:
                levels=np.zeros(len(d),int)
                if match!='none':
                    for lab,k in [('AC','AK'),('WT','KO')]:
                        for mark,bins in [('h',8),('s',3)]:
                            value=train[lab+'_'+mark]
                            if match=='mean':
                                value=(value+train[k+'_'+mark])/2 if lab=='AC' else (value+train['Hxd_'+mark]+train['KO_'+mark])/3
                            levels=bins*levels+pd.qcut(value,q=bins,labels=False,duplicates='drop')
                    levels=levels*2+d.type.eq('I').to_numpy(int)
                order=np.lexsort((np.arange(len(d)),signal,levels))
                counts=np.bincount(levels)
                size=counts[levels[order]]
                rank=np.arange(len(d))-np.repeat(np.cumsum(counts)-counts,counts)
                lo=order[rank<size//5];hi=order[rank>=size-size//5]
                assert np.array_equal(levels[lo],levels[hi])
                for y,x in [('KO','WT'),('Hxd','WT'),('AK','AC')]:
                    for mark in ['h','s','m']:
                        def diff(k):
                            z=test[k+'_'+mark]
                            return z[lo].mean(axis=0)-z[hi].mean(axis=0)
                        u,v=diff(y),diff(x)
                        b,l,h=gradient(u,v,y=='AK')
                        rows.append(dict(test_fold=fold,train_score=group,assay=y,match=match,mark=mark,n_each=len(lo),n_ctrl=len(v),n_mut=len(u),effect=b,lower=l,upper=h,**{f'ctrl{i}':val for i,val in enumerate(v)},**{f'mut{i}':val for i,val in enumerate(u)}))
    result=pd.DataFrame(rows)
    write(result,O/'array_heldout.tsv')
    print(result.query("mark=='h'").pivot(index=['test_fold','train_score','match'],columns='assay',values='effect').round(3))
if __name__=='__main__':
    d=pd.read_parquet(K/'mm285.parquet')
    comparison(d,assays(d))
