# investigations/noncg/code/reagent_libraries.py
"""Test replicate-level GST responses in windows chosen only by pilot DNA modification."""
from pathlib import Path
import itertools,os
import pandas as pd
import numpy as np
from scipy.stats import t
from measure import tracks
from panel_features import BASE,OUT,get_frame,AUT
from pilot_quantify import SIDS

def fit(g):
    # The high/low ratio removes a sample-wide multiplicative scaling factor.
    y=g.log2ratio.to_numpy()
    lab=(g.condition=='mut').to_numpy()
    batches=pd.get_dummies(g.batch,drop_first=True,dtype=float).to_numpy()
    x=np.column_stack((np.ones(len(y)),lab,batches))
    design_inv=np.linalg.inv(x.T@x)
    b=design_inv@x.T@y
    df=len(y)-x.shape[1]
    dev=y-x@b
    se=np.sqrt((dev@dev)/df*design_inv[1,1]) if df>0 else np.nan
    width=t.ppf(.975,df)*se if df>0 else np.nan
    assert np.isclose(b[1],y[lab].mean()-y[~lab].mean())
    # Permutations within each preparation batch. These are sensitivity checks,
    # not formal randomization p-values unless this exchangeability is warranted.
    blocks=[np.flatnonzero(g.batch.to_numpy()==key) for key in g.batch.unique()]
    assert all(lab[r].sum()*2==len(r) for r in blocks)
    sets=[list(itertools.combinations(r,len(r)//2)) for r in blocks]
    idx=np.asarray([sum(m,()) for m in itertools.product(*sets)])
    values=2*y[idx].mean(1)-2*y.mean()
    exact=(np.abs(values)>=abs(b[1])-1e-10).mean()
    # If opposite labels with the same nominal suffix really were matched,
    # swap only within those pairs to see how much that constraint matters.
    code=g.batch.astype(str)+'_'+g.replicate.astype(str)
    codes=np.unique(code)
    pairdiff=[]
    for name in codes:
        i=np.flatnonzero(code==name)
        assert len(i)==2 and lab[i].sum()==1
        pairdiff.append(y[i[lab[i]]][0]-y[i[~lab[i]]][0])
    direction=np.array(list(itertools.product([-1.,1.],repeat=len(pairdiff))))
    pairperm=(np.abs(direction@pairdiff/len(pairdiff))>=abs(b[1])-1e-10).mean()
    return dict(n_ctrl=sum(~lab),n_mut=sum(lab),df=df,diff_log2ratio=b[1],se=se,ci95_low=b[1]-width,ci95_high=b[1]+width,
                ctrl_min=y[~lab].min(),ctrl_max=y[~lab].max(),mut_min=y[lab].min(),mut_max=y[lab].max(),
                two_sided_batch_permutation=exact,n_batch_perm=len(idx),two_sided_pair_swap=pairperm,n_pair_perm=len(direction))

def run():
    cols=['chr','row','start','width','signal_ok','ncg','cg_coverage','overlap_GST401','overlap_GSTbroad','overlap_GST401_up','overlap_GST401_down',
          'adult_ub_log','adult_mCG_diff','adult_modCG_diff','emseq_CA_min','emseq_CAC_min','emseq_CC_min',
          'wgbs_CA_min','wgbs_CAC_min','wgbs_CC_min']
    ctx=['CA','CAC','CC','CTC']
    cols += [f'{m}_{c}_diff' for m in ['emseq','wgbs'] for c in ctx]
    d=get_frame('tile',cols)
    # The first two groups of male-like pilot animals and WGBS replicate the directional analysis.
    meta=tracks().query("mark=='gst'")
    values=[]
    for chrom in AUT:
        raw=pd.read_parquet(BASE/f'{chrom}.parquet',columns=['row','start']+meta.track.to_list(),filters=[('row','<',0)])
        assert raw.row.to_list()==d.loc[d.chr==chrom,'row'].to_list()
        assert raw.start.to_list()==d.loc[d.chr==chrom,'start'].to_list()
        values.append(raw[meta.track].to_numpy(dtype='f8'))
    values=np.vstack(values)
    rows=[]
    tracks_data=meta[['stage','condition','batch','replicate','role','track']].reset_index(drop=True)
    for method in ['emseq','wgbs']:
        good=d.signal_ok&(d.width==10000)&(d.ncg>=10)&(d.cg_coverage>=.7)
        mins=(50,25,25) if method=='emseq' else (10,5,5)
        good&=(d[method+'_CA_min']>=mins[0])&(d[method+'_CAC_min']>=mins[1])&(d[method+'_CC_min']>=mins[2])
        for subset,q in [('all',good),('no_diff_GST',good&((d.overlap_GST401_up+d.overlap_GST401_down)==0)),
                         ('no_GST',good&((d.overlap_GST401+d.overlap_GSTbroad)==0)),('low_Ub_change',good&(d.adult_ub_log.abs()<=.1)),
                         ('low_CG_change',good&(d.adult_mCG_diff.abs()<=1)&(d.adult_modCG_diff.abs()<=1))]:
            for c in ctx:
                x=d[method+'_'+c+'_diff']
                i=q&x.notna()
                lower,upper=x[i].quantile([.1,.9]).to_numpy()
                # Keep ties. Record the resulting counts.
                lo=i&(x<=lower);hi=i&(x>=upper)
                if lower>=upper or (lo&hi).any():raise ValueError((method,subset,c,lower,upper))
                low=values[lo].mean(0);high=values[hi].mean(0)
                frame=tracks_data.assign(selector=method,context=c,population=subset,n_total=i.sum(),n_high=hi.sum(),n_low=lo.sum(),
                                         cut_low=lower,cut_high=upper,mean_low=low,mean_high=high,log2ratio=np.log2(high/low))
                rows.append(frame)
    d=pd.concat(rows,ignore_index=True)
    d.to_csv(OUT/'GST_library_ratios.tsv',sep='\t',index=False,float_format='%.10g')
    result=[]
    for (method,c,subset,stage),g in d.groupby(['selector','context','population','stage']):
        for batch,z in [('primary',g[g.role=='primary']),*list(g.groupby('batch'))]:
            result.append(dict(selector=method,context=c,population=subset,stage=stage,batch=batch,n_total=z.n_total.iloc[0],
                               n_high=z.n_high.iloc[0],n_low=z.n_low.iloc[0],**fit(z)))
    tab=pd.DataFrame(result)
    tab.to_csv(OUT/'GST_library_effects.tsv',sep='\t',index=False,na_rep='NA',float_format='%.9g')
    print(tab.query("population=='all' and batch=='primary'").round(5).to_string(index=False))

if __name__=='__main__':run()
