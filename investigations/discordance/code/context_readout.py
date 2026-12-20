# investigations/discordance/code/context_readout.py
"""Inspect resolution of group means and performance away from the marker selection."""
import numpy as np
import pandas as pd
from itertools import product
from scipy.stats import spearmanr
from context_model import DEST,inputs
from regions import TAB,AUTO,write

def summarize_one(t,models,subset):
    y=t.response.to_numpy()
    ch=t.chrom.str[3:].to_numpy(int)
    den=((y-y.mean())**2).sum()
    out=[]
    yc=(y-y.mean())
    signal=yc@(t.other_sex-t.other_sex.mean())/den
    for name in models:
        pred=t[name].to_numpy()
        residual=y-pred
        nc=np.bincount(ch,weights=yc**2,minlength=20)[1:]
        sc=np.bincount(ch,weights=residual**2,minlength=20)[1:]
        order=np.argsort(pred)
        tails=max(1,len(y)//5)
        top=order[-tails:]
        bottom=order[:tails]
        out.append((subset,name,len(t),signal,1-(residual@residual)/den,spearmanr(y,pred).statistic,
                    y[top].mean(),y[bottom].mean(),tails,(y[bottom]< -5).sum(),(y[top]>5).sum(),
                    *list(1-(sc.sum()-sc)/(nc.sum()-nc))))
    return pd.DataFrame(out,columns=['population','model','n','cross_signal','q2','rho','high','low','per_tail','low_below5','high_above5',*AUTO])

def main():
    readouts=[]
    contrasts=[]
    transfer=[]
    for fold in [0,1]:
        u,m=inputs(fold)
        for sex,key in product(['F','M'],['core','shape']):
            frame=pd.concat([pd.read_parquet(DEST/f'{fold}_{sex}_{key}_{k}.parquet') for k in range(5)]).set_index('site').loc[u.site]
            assert np.array_equal(frame.start,u.start)
            assert frame.index.is_unique and frame.test_sex.eq(sex).all()
            np.testing.assert_allclose(frame.response,u[key+'_'+sex])
            frame=frame.reset_index()
            settings=dict(screen=fold+1,test_sex=sex,outcome=key)
            simple=[k for k in frame if k in m or k.endswith('_other')]
            for sub,keep in [('all',frame.site.notna()),('U',frame.Ub_hi),('U_neither',frame.Ub_hi&frame.arm.eq('other')),('neither',frame.arm.eq('other'))]:
                readouts.append(summarize_one(frame[keep],simple,sub).assign(**settings))
            for high in [True,False]:
                h=frame[frame.Ub_hi] if high else frame
                for arm,y in h.groupby('arm'):
                    transfer.append(dict(**settings,ub_filter=high,arm=arm,n=len(y),**y[['response','other_sex']+simple].mean().to_dict()))
            # Transfer a model trained without either marker to the original matched groups.
            w=pd.read_parquet(TAB/'weights.parquet')
            sel=w[(w.comparison=='raw_U')&(w.assignment==f'w{fold+1}{fold+1}{sex}')]
            for arm,t in sel.groupby('group'):
                z=t.merge(u[['row','site']],on='row',validate='one_to_one').merge(frame,on='site',validate='one_to_one')
                assert z.arm.eq(arm).all() and z.Ub_hi.all()
                assert abs(z.weight.sum())>.90
                means={k:np.average(z[k],weights=z.weight) for k in ['response','other_sex']+simple}
                contrasts.append(dict(**settings,arm=arm,n=len(z),mass=z.weight.sum(),**means))
            frame.to_parquet(TAB/f'pred_{fold+1}{sex}_{key}.parquet',index=False,compression='zstd')
    x=pd.concat(readouts)
    y=pd.DataFrame(transfer)
    z=pd.DataFrame(contrasts)
    write(x,TAB/'context_folds.tsv')
    write(y,TAB/'context_groups.tsv')
    write(z,TAB/'context_transfer.tsv')
    q=x.groupby(['population','model','outcome'])[['n','q2','rho','low','high','cross_signal',*AUTO]].mean()
    q['interval']=2.100922*np.sqrt(18)*np.std(q[AUTO].to_numpy(),axis=1)
    write(q.reset_index().drop(columns=AUTO),TAB/'context_performance.tsv')
    print(q.q2.unstack(['outcome','population']).round(4).to_string())
    avg=z.groupby(['outcome','arm']).mean(numeric_only=True)
    print(avg.round(3).T.to_string())
    print('Screen sizes and predictions, raw-U only')
    print(y[y.ub_filter&y.outcome.eq('shape')].groupby('arm')[['response','cpg_k36','control','control_other','all']].mean().round(3))
    print('Cross-sex signal, observed held subgroups')
    print(q.loc[(slice(None),'all','core'),['n','cross_signal','q2','rho','low','high','interval']].round(3))
    write(pd.DataFrame([dict(model=name,terms=','.join(v)) for name,v in m.items()]),TAB/'context_terms.tsv')
if __name__=='__main__':main()
