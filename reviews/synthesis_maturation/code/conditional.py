# reviews/synthesis_maturation/code/conditional.py
"""Direct tests of whether the gain far from KR cores is restricted to regions normally losing CG."""
from itertools import product
from compare import *

def resample(values,w,chrom):
    v=np.hstack([np.ones((len(w),1)),values])
    assert np.isfinite(v).all()
    sums=np.column_stack([np.bincount(chrom,weights=w*x,minlength=20)[1:] for x in v.T])
    mat=BOOT@sums
    assert mat[:,0].min()>0
    return mat[:,1:]/mat[:,0,None],sums

def conditional():
    p,w=definitions()
    d=par(KEEP/'cg.parquet',filters=[('coverage','=','c1_depth5')]).set_index('row')
    keep=d[['core_n','mid_n','outer_n']].min(1)>0
    d=d.loc[keep]
    library=lab=laboratory('cg')
    screening=read(T).set_index('column')
    sub=w[(w.comparison=='raw_U')&w.row.isin(d.index)]
    y=sub.join(d,on='row').join(p[['chr_n']],on='row')
    assert np.isfinite(y.core_T0).all() and (y.w>0).all()
    ys=[]
    for sc,x in y.groupby('assignment'):
        key=lab[sc]
        suffix=screening.at[sc,'early_screen']-1
        batch=screening.at[sc,'adult_screen']-1
        z=x[['row','assignment','group','w','chr_n']].copy()
        for band in BANDS:
            # Hold the measured pools out of each criterion.
            aa=[band+'_T'+str(8+batch+s) for s in (0,2)]
            ee=[band+'_T'+str(suffix+s) for s in (0,2)]
            actual=[band+'_'+v for v in key.values()]
            assert not (set(aa+ee)&set(actual))
            z[band+'_screen']=x[aa].mean(1)-x[ee].mean(1)
            z[band+'_development']=x[band+'_'+key['adult_C']]-x[band+'_'+key['P12_C']]
            z[band+'_effect']=x[band+'_'+key['adult_M']]-x[band+'_'+key['adult_C']]
            z[band+'_effect_P12']=x[band+'_'+key['P12_M']]-x[band+'_'+key['P12_C']]
            z[band+'_ref_P7']=x[band+'_Granule']-x[band+'_P7']
            z[band+'_ref_P21']=x[band+'_Granule']-x[band+'_P21']
        ys.append(z)
    y=pd.concat(ys,ignore_index=True)
    y.to_parquet(OUT/'conditional_windows.parquet',index=False,compression='zstd')
    tests=['ref_P7','ref_P21','screen']
    values=y.columns[5:]
    rows=[]
    results=[]
    for zones,grade,method in product([['outer'],['core','outer'],['core','mid','outer']],[0,2],['lab','public','both','none']):
        if method=='none' and (grade or len(zones)>1):continue
        criteria={'lab':tests[-1:],'public':tests[:2],'both':tests,'none':[]}[method]
        key=dict(bands='+'.join(zones),threshold=grade,selection=method)
        mask=np.ones(len(y),bool)
        for a,b in product(zones,criteria):
            mask&=y[a+'_'+b]>grade
        selected=y[mask]
        for group in ['KR','Ac']:
            b=[]
            for assignment,x in selected[selected.group==group].groupby('assignment'):
                v,_=resample(x[values].to_numpy(),x.w.to_numpy(),x.chr_n.to_numpy())
                b.append(v)
                rows.append(dict(**key,arm=group,assignment=assignment,n=len(x),mass=x.w.sum(),ess=x.w.sum()**2/(x.w**2).sum(),
                                 **dict(zip(values,v[0]))))
            assert len(b)==8
            m=np.mean(b,axis=0)
            for j,v in enumerate(values):
                results.append(dict(**key,arm=group,column=v,**summary(m[:,j])))
    write(rows,'conditional_assignments.tsv')
    out=write(results,'conditional.tsv')
    print(out.query("column in ('outer_effect','outer_development','core_effect') and arm=='KR'").pivot(
            index=['bands','threshold','selection'],columns='column',values='mean').round(3))

def either_band():
    # Identical support in both primary bands only, for the exact original outer contrast.
    p,w=definitions()
    a=par(KEEP/'cg.parquet',filters=[('coverage','=','c12_depth5')]).set_index('row')
    valid=a[['core_n','outer_n']].min(1)>0
    x=w[w.row.isin(a.index[valid])&w.comparison.isin(['raw_U','original'])]
    pools=laboratory('cg')
    levels=[]
    records=[]
    for panel in ['raw_U','original']:
        values=[]
        for sc,t in x[x.comparison==panel].groupby('assignment'):
            cols=SOURCES+AGES+[pools[sc][k] for k in ['P12_C','adult_C','adult_M']]
            z=[]
            for g in ['KR','Ac']:
                y=t[t.group==g]
                v=a.loc[y.row]
                core=v[['core_'+k for k in cols]].to_numpy()
                outer=v[['outer_'+k for k in cols]].to_numpy()
                inputs=core-outer
                val,_=resample(inputs,y.w.to_numpy(),p.loc[y.row,'chr_n'].to_numpy())
                vals=dict(zip(SOURCES+AGES+['P12_C','adult_C','adult_M'],val[0]))
                z.append(val)
                levels.append(dict(panel=panel,assignment=sc,arm=g,n=len(y),ess=y.w.sum()**2/(y.w**2).sum(),
                                   mass=y.w.sum(),core_n=v.core_n.sum(),outer_n=v.outer_n.sum(),**vals))
            values.append(z[1]-z[0])
        y=np.stack(values)
        for k in [1,7,12]:
            source=np.concatenate([y[:,:,:k],y[:,:,-5:-1]],axis=2)
            assert source.shape[2]==k+4
            observed=y[:,:,-1]-y[:,:,-2]
            span=np.ptp(source,axis=2)
            for metric,q in [('observed',observed),('span',span),('excess',observed-span)]:
                records.append(dict(panel=panel,mature=k,metric=metric,**summary(q.mean(0))))
    write(levels,'two_band_levels.tsv')
    print(write(records,'two_band_bounds.tsv').round(3))

if __name__=='__main__':
    conditional()
    either_band()
