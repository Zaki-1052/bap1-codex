# reviews/synthesis_region_check/code/shape.py
"""Diagnose weak linear association with share despite its positive rank correlation."""
import numpy as np
import pandas as pd
from scipy.stats import t
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import LeaveOneGroupOut

from shared import ALL, panel, calculate, pilot_panel, emit
from models import design, BASE

EXPOSURES=['emseq_CAC','all_CAC_diff']
TARGETS=['F_T','F_share','F_H','F_M']
COVARIATES=['F1_share','F2_share','F1_T','F2_T','F_T_ctrl','F_share_ctrl','adult_ub_raw',
            'cov_change','P13_change','adult_change']
RANK_EDGES=[0,1,*range(5,100,5),99,100]
KNOT_PCT=[1,5,25,50,75,95,99]

def by_rank(x):
    records=[]
    for measure in EXPOSURES:
        raw=x[measure]
        q=pd.cut(raw.rank(pct=True)*100,RANK_EDGES,right=True,labels=False,include_lowest=True)
        assert not q.isna().any()
        z=(raw-raw.mean())/raw.std(ddof=0)
        for label in TARGETS+COVARIATES:
            y=x[label]
            v=(y-y.mean())/y.std(ddof=0)
            assert np.isfinite(v).all()
            # The mean cross-product of population-standardized variables equals Pearson r.
            contribution=(v*z)/len(x)
            np.testing.assert_allclose(contribution.sum(),raw.corr(y),atol=1e-12)
            for k,g in x.groupby(q):
                ids=g.index
                counts=g.groupby('chrom')[label].agg(['sum','size']).reindex(ALL,fill_value=0)
                omit=(g[label].sum()-counts['sum'])/(len(g)-counts['size'])
                assert np.isfinite(omit).all()
                half=t.ppf(.975,18)*np.sqrt(18)*omit.std(ddof=0)
                m=g[label].mean()
                records.append([measure,label,RANK_EDGES[k],RANK_EDGES[k+1],len(g),g[measure].min(),g[measure].max(),
                                g[measure].mean(),m,m-half,m+half,contribution.loc[ids].sum()])
    return pd.DataFrame(records,columns=['exposure','outcome','low_percent','high_percent','n','smallest_x','largest_x',
                                         'mean_x','mean_y','genome_lo','genome_hi','contribution_to_r'])

def predict(x):
    effects=[]
    blocks=[]
    knots=[]
    y=x[TARGETS].to_numpy()
    for exposure in EXPOSURES:
        u=x[exposure].to_numpy()
        for model in ['alone','chromatin_RNA_PC']:
            base=x[BASE].to_numpy() if model!='alone' else np.empty((len(y),0))
            sse=np.zeros((19,3,len(TARGETS)))
            sst=np.zeros((19,len(TARGETS)))
            for tr,te in LeaveOneGroupOut().split(base,y,groups=x.chrom):
                chrom=x.chrom.iloc[te].unique().item()
                j=ALL.index(chrom)
                k=np.percentile(u[tr],KNOT_PCT)
                assert (np.diff(k)>0).all()
                if model=='alone':
                    knots.append([exposure,chrom,*k])
                full=np.column_stack([base,u,np.maximum(u[:,None]-k,0)])
                sst[j]=np.square(y[te]-y.mean(0)).sum(0)
                for tag,width in enumerate([base.shape[1],base.shape[1]+1,full.shape[1]]):
                    if not width:
                        p=y[tr].mean(0)
                    else:
                        scaler=StandardScaler().fit(full[tr,:width])
                        fit=LinearRegression().fit(scaler.transform(full[tr,:width]),y[tr])
                        p=fit.predict(scaler.transform(full[te,:width]))
                    sse[j,tag]=np.square(y[te]-p).sum(0)
            np.testing.assert_allclose(sst.sum(0),np.square(y-y.mean(0)).sum(0))
            for i,label in enumerate(TARGETS):
                vals=sse[:,:,i]
                total=sst[:,i]
                key=[exposure,model,label]
                blocks.extend([key+[c,total[j],*vals[j]] for j,c in enumerate(ALL)])
                q=1-vals.sum(0)/total.sum()
                for a,b,term in [(0,1,'linear'),(1,2,'curvature'),(0,2,'combined')]:
                    diff=vals[:,a]-vals[:,b]
                    omit=(diff.sum()-diff)/(total.sum()-total)
                    half=t.ppf(.975,18)*np.sqrt(18)*omit.std()
                    d=q[b]-q[a]
                    effects.append(key+[term,len(y),q[a],q[b],d,d-half,d+half,(diff>0).sum()])
    idx=['exposure','base','outcome']
    return (pd.DataFrame(effects,columns=idx+['addition','bins','Q2_before','Q2_after','delta','genome_lo','genome_hi','wins']),
            pd.DataFrame(blocks,columns=idx+['test_chrom','sst','base_sse','linear_sse','curve_sse']),
            pd.DataFrame(knots,columns=['exposure','test_chrom']+['p'+str(q) for q in KNOT_PCT]))

if __name__=='__main__':
    d=design(calculate(panel()))
    z=pilot_panel(d.loc[d.valid])
    ranks=by_rank(z)
    print(ranks[ranks.outcome=='F_share'].round(4).to_string(index=False))
    fit,blocks,knots=predict(z)
    print(fit[fit.outcome.isin(['F_T','F_share'])].round(5).to_string(index=False))
    emit(ranks,'quantile_means.tsv')
    emit(fit,'shape_gains.tsv')
    emit(blocks,'shape_chrom.tsv')
    emit(knots,'training_knots.tsv')
