# investigations/sequence/paired_summary.py
"""Log-ratios of cross-products on the same high and low preference windows."""
from pairs import *
from summarize import ranges,ORDER

KEY=['population','method','feature','contrast','group','design']
COUNT=['windows','high','low','pairs','available']


def estimates(s):
    d={}
    for x in FORMS:
        if x+'_h0' not in s:continue
        d[x+'_h0']=100*s[x+'_h0']/s['windows']
        d[x+'_l0']=100*s[x+'_l0']/s['windows']
        d[x+'_h1']=100*s[x+'_h1']/s['windows']
        d[x+'_l1']=100*s[x+'_l1']/s['windows']
        d[x+'_start']=d[x+'_h0']-d[x+'_l0']
        d[x+'_end']=d[x+'_h1']-d[x+'_l1']
        d[x+'_high']=d[x+'_h1']-d[x+'_h0']
        d[x+'_low']=d[x+'_l1']-d[x+'_l0']
        d[x+'_difference']=d[x+'_high']-d[x+'_low']
    for col in s:
        if not col.endswith('_p'):continue
        name=col[:-2]
        p=s[col];q=s[name+'_q']
        eligible=(np.minimum(p,q)>0)
        estimate=np.log2(np.divide(p,q,out=np.full_like(p,np.nan),where=eligible))
        d[name]=estimate
        d[name+'_mass']=(p+q)/s['windows']
    if 'H_start' in d:
        # Ratio of group means. Pair-weighted base_HM and end_HM measure a
        # distinct conditional contrast over the same eligible windows.
        h={k:100*d['H_'+k]/(d['H_'+k]+d['M_'+k]) for k in ['h0','l0','h1','l1']}
        d['share_start']=h['h0']-h['l0']
        d['share_end']=h['h1']-h['l1']
        d['share_difference']=d['share_end']-d['share_start']
    return d


def main(mode):
    source=TAB/f'pairs_{mode}_chrom.tsv.gz'
    d=read(source,dtype={'split':str})
    assert not d.duplicated(['chrom','group','split','contrast','method','feature','population']).any()
    assert set(d.chrom)==set(AUTO) and d.method.eq(mode).all()
    fields=d.columns[d.dtypes.map(pd.api.types.is_numeric_dtype)]
    d['design']=np.where(d.split.eq('batch'),'other_halves','main')
    assert all(k in fields for k in COUNT)
    rows=[];issues=[];splits=[]
    for group,x in d.groupby(KEY):
        header=dict(zip(KEY,group))
        info=sorted(x.split.unique())
        if info not in [['00'],['batch'],ORDER]:
            issues.append(dict(**header,reason='incomplete assignments'))
            continue
        ids=pd.MultiIndex.from_product([info,AUTO],names=['split','chrom'])
        cs=x.set_index(['split','chrom']).reindex(ids,fill_value=0)[fields]
        y=cs.to_numpy(float).reshape(len(info),19,-1)
        z=y.sum(axis=1,keepdims=True)
        pack=np.concatenate([z,z-y],axis=1)
        data={field:pack[:,:,j] for j,field in enumerate(fields)}
        supp={q+'_'+k:int(func(data[q][:,0])) for q in COUNT for k,func in [('min',np.min),('max',np.max)]}
        if supp['windows_min']<100 or data['windows'].min()<40:
            issues.append(dict(**header,**supp,reason='fewer than 100 windows, or fewer than 40 on omission'))
            continue
        stats=estimates(data)
        for j,k in enumerate(info):
            splits.append(dict(**header,split=k,**{nm:int(data[nm][j,0]) for nm in COUNT},
                               **{nm:v[j,0] for nm,v in stats.items()}))
        for nm,v in stats.items():
            if not np.isfinite(v).all():
                issues.append(dict(**header,**supp,reason='zero product',measure=nm))
            else:rows.append(dict(**header,**supp,measure=nm,**ranges(v)))
    results=pd.DataFrame(rows)
    write(results,TAB/f'pairs_{mode}.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(splits),TAB/f'pairs_{mode}_by_split.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(issues,columns=[*KEY,*supp,'measure','reason']),TAB/f'pairs_{mode}_unsupported.tsv')
    v=results.query("design=='main' and group in ['all','loss','gain','gain_both','loss_ac_loss','gain_ac_loss','ub_gain','atac_loss'] and contrast in ['adult','Li39','Gu_a1'] and feature in ['A','TM'] and measure in ['T_start','H_start','T_difference','H_difference','base_TU','base_HM','share_start','odds_TU','odds_HM','factor_T','factor_U']")
    print(v.pivot(index=['feature','contrast','group','windows_min'],columns='measure',values='value').round(3).to_string())
    print('results',len(rows),'skipped',len(issues))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['main','depth5','strong','external'])
    main(p.parse_args().stage)
