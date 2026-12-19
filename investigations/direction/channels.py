# investigations/direction/channels.py
"""Compare age, orientation and modification chemistry without clipping signed T−H."""
from same_sites import *
from itertools import combinations
from summarize import ranges

POPULATIONS=['gain','loss','gain_ac_loss','loss_ac_loss','gain_both','gain_neither']
ACTIONS=['primary','common_nano','high','common_deep']
GRADE=['both','opposed','Astrong','TMstrong','shift']
FORMS=['T','H','T_minus_H','H_above_T','T_zero','depth_T','depth_H']
POINT=['favored','other','gap','level']
MICE=['W7_1','W7_2','W79_1','W79_2','N8_1','N8_2']
IDX=['support','class_name','group']
VALUES=[f'{m}_{s}_{j}' for m in MICE for s in FORMS for j in POINT]


def make(d):
    s,ok=measure(d,'WGBS')
    h,ok2=measure(d,'TAB')
    assert np.array_equal(ok,ok2)
    s=s.reshape(-1,4,2,2)
    h=h.reshape(-1,4,2,2)
    nano,depth=ont(d)
    tv=np.concatenate([100*s[:,:,:,0],nano[:,:,:,0]],axis=1)
    hv=np.concatenate([100*h[:,:,:,0],nano[:,:,:,1]],axis=1)
    td=np.concatenate([s[:,:,:,1],depth],axis=1)
    hd=np.concatenate([h[:,:,:,1],depth],axis=1)
    m=tv-hv
    # Count estimates inconsistent with a fully identified mixture. These
    # events are retained as signed estimates in the separate assays.
    y=np.stack([tv,hv,m,(m< -1.e-8)*100.,(tv==0)*100.,td,hd],axis=3)
    bad=np.any(m[:,4:]< -1.e-7,axis=(1,2))&d['nano_main']
    assert not bad.any()
    low=np.minimum(td[:,:4].min((1,2)),hd[:,:4].min((1,2)))
    return y,low


def collapse(d,x,low):
    info=[];result=[]
    for key,strong,orient,_,_ in classes(d):
        if key not in GRADE:continue
        for support in ACTIONS:
            if support not in ['primary','common_nano'] and key not in ['both','opposed']:continue
            include=support.startswith('common')
            base=d['exact']&(low>=(3 if support in ['high','common_deep'] else 1))&strong
            if include:base&=d['nano_main']
            ix=np.flatnonzero(base)
            y=x[ix]
            if not include:y[:,4:]=0. # placeholders dropped before any reporting
            flip=orient[ix]<0
            y[flip]=y[flip,:,::-1,:]
            assert np.isfinite(y).all()
            a,b=np.moveaxis(y,2,0)
            joined=np.stack([a,b,a-b,(a+b)/2],axis=3)
            assert joined.shape==(len(ix),6,len(FORMS),len(POINT))
            for split in ORDER:
                for group in POPULATIONS:
                    g=d['sets'][group,split][ix]
                    c=d['chrom'][ix[g]].astype(int)-1
                    n=np.bincount(c,minlength=19)
                    block=joined[g].reshape(len(c),-1)
                    by=np.column_stack([np.bincount(c,weights=v,minlength=19) for v in block.T])
                    np.testing.assert_allclose(by.sum(0),block.sum(0),rtol=1.e-7,atol=1.e-7)
                    for i,chrom in enumerate(AUTO):
                        info.append(dict(support=support,class_name=key,group=group,screen=split,chrom=chrom,
                                   n=int(n[i])))
                        result.append(by[i])
        print('completed',key,len(info),flush=True)
    return pd.concat([pd.DataFrame(info),pd.DataFrame(np.stack(result),columns=VALUES)],axis=1)


def summarize_block(raw):
    out=[];exchanges=[]
    for key,q in raw.groupby(IDX,sort=False):
        tag=dict(zip(IDX,key))
        have=tag['support'].startswith('common')
        order=pd.MultiIndex.from_product([ORDER,AUTO],names=['screen','chrom'])
        a=q.set_index(order.names).loc[order,['n',*VALUES]].to_numpy().reshape(4,19,-1)
        total=a.sum(1,keepdims=True)
        z=np.concatenate([total,total-a],axis=1)
        n=z[:,:,0]
        if n.min()<40:raise ValueError(('incomplete set',key,n.min()))
        tag.update(n_min=int(n[:,0].min()),n_max=int(n[:,0].max()))
        v=(z[:,:,1:]/n[:,:,None]).reshape(4,20,6,len(FORMS),len(POINT))
        np.testing.assert_allclose(v[:,:,:,0]-v[:,:,:,1],v[:,:,:,2],atol=1.e-8)
        m=np.moveaxis(v,2,0)
        series=dict(zip(MICE[:6 if have else 4],m))
        series['W7']=m[:2].mean(0)
        series['W79']=m[2:4].mean(0)
        series['W_age']=series['W79']-series['W7']
        if have:
            series['N8']=m[4:].mean(0)
            series['W7_minus_N8']=series['W7']-series['N8']
            series['W79_minus_N8']=series['W79']-series['N8']
        for effect,y in series.items():
            result=ranges(y)
            for j,form in enumerate(FORMS):
                for k,point in enumerate(POINT):
                    out.append(dict(**tag,sample=effect,form=form,position=point,
                          **{w:val[j,k] for w,val in result.items()}))
        if tag['support']=='primary':
            for old in combinations(range(4),2):
                young=sorted(set(range(4))-set(old))
                resid=(m[list(old)].mean(0)-m[young].mean(0))[:,0].mean(0)
                for j,form in enumerate(FORMS[:3]):
                    exchanges.append(dict(**tag,form=form,as_older=','.join(MICE[i] for i in old),
                              actual=old==(2,3),difference=resid[j,2],change=resid[j,3]))
    x=pd.DataFrame(out)
    y=pd.DataFrame(exchanges)
    for metric in ['difference','change']:
        z=y.groupby([*IDX,'form'])[metric].transform(lambda s:np.max(abs(s)))
        y['max_'+metric]=np.isclose(y[metric].abs(),z,atol=1.e-7)
    write(y,TAB/'channel_age_exchanges.tsv',float_format='%.10g')
    write(x,TAB/'channels.tsv.gz',float_format='%.10g')
    v=x[(x.position=='gap')&x.support.eq('common_nano')&x.group.isin(['gain','loss'])&
        x['sample'].isin(['W7','W79','W_age','N8'])&x.form.isin(['T','H','T_minus_H'])]
    print(v.pivot(index=['class_name','group','n_min','sample'],columns='form',values='value').round(3).to_string())


def main():
    d=data(fields=['pos','chrom','masks','he','depth','nano','nano_main','code','shift','exact'],stages=['TAB','WGBS'])
    a,t=make(d)
    rows=collapse(d,a,t)
    # Primary rows contain no nanopore values. Do not distribute zeros for
    # these unavailable estimates, even in a sufficient-statistics table.
    columns=[c for c in VALUES if c.startswith('N8_')]
    export=rows.copy()
    export.loc[~export.support.str.startswith('common'),columns]=np.nan
    write(export,TAB/'channel_sums.tsv.gz',float_format='%.12g')
    summarize_block(rows)


if __name__=='__main__':main()
