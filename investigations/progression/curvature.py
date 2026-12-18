# investigations/progression/curvature.py
"""Is the weak linear association of combined CG with age hiding a nonlinear pattern?"""
import os
os.environ['JOBLIB_MULTIPROCESSING']='0'
from data import *
from sklearn.preprocessing import SplineTransformer
from sklearn.linear_model import Ridge
from scipy.stats import spearmanr
from holdout import halves,transform

def model_outputs(age,age2,early,ac,source,target,chrom):
    predictions={key:np.full(len(age),np.nan) for key in ['linear','hinge','spline','spline_early','both_changes','separate_ages']}
    for c in AUTO:
        test=chrom==c
        if not test.any():continue
        train=~test
        # Piecewise linear by the sign of maturation, and separate cubic spline specifications.
        def basis(s):
            f=SplineTransformer(n_knots=7,degree=3,knots='quantile',include_bias=False,extrapolation='constant')
            return f.fit(s[train,None]).transform(s[:,None])
        curve=basis(age)
        specs={'linear':age[:,None], 'hinge':np.column_stack([age,np.maximum(0,age)]), 'spline':curve,
               'spline_early':np.column_stack([curve,basis(early)]),
               'both_changes':np.column_stack([curve,basis(early),basis(age2)]),
               'separate_ages':np.column_stack([basis(ac),basis(ac-age),basis(early)])}
        for key,x in specs.items():
            ridge=Ridge(alpha=1.e-6 if key in ['linear','hinge'] else 1.,solver='cholesky')
            predictions[key][test]=ridge.fit(x[train],source[train]).predict(x[test])
    return predictions


def compare(region,label,v,z,chrom):
    # Average early samples across the four ways of assigning a male and female
    # control to form the control age difference. Use the other controls in the
    # early genotype effect with all four mutants for a lower-variance estimate.
    rows=[]
    keep=[]
    for train,k,ids in halves():
        if k%4!=0:continue
        a,b=transform(ids)
        yc,ym,ac,am=(v@a.T).T
        yc2,ym2,ac2,am2=(v@b.T).T
        d=ac-yc
        d2=(z@a[2])-(z@a[0])
        early=(ym+ym2)/2-yc2
        test=am2-ac2
        source=am-ac
        pred=model_outputs(d,d2,early,ac,source,test,chrom)
        for key,h in pred.items():
            assert np.isfinite(h).all()
            loss=(h-test)**2
            rows.append(dict(panel=region,metric=label,model=key,test_batch=3-train,control_split=k,n=len(d),
                       q2=1-loss.mean()/test.var(),rho=spearmanr(test,h).statistic,
                       sign_negative=(d<0).sum(),mean_if_development_negative=test[d<0].mean() if (d<0).any() else np.nan,
                       mean_if_development_positive=test[d>0].mean() if (d>0).any() else np.nan))
    return pd.DataFrame(rows)


def main():
    results=[]
    for panel in ['genes','long','grid']:
        t,m=inputs(panel)
        mask=dict(populations(panel,t))[panel]
        c=t.chrom[mask].to_numpy()
        y=m[mask]
        for mark,x,ok in measures(y):
            if mark not in ['total','share','hmc']:continue
            z=y[ok,:,1] if mark=='total' else (y[ok].sum(axis=-1) if mark=='share' else y[ok,:,0])
            r=compare(panel,mark,x,z,c[ok])
            print(panel,mark,r.groupby('model').q2.mean().round(4).to_dict(),flush=True)
            results.append(r)
    out=pd.concat(results)
    write(out,TAB/'nonlinear.tsv')
    write(out.groupby(['panel','metric','model','test_batch'],as_index=False)[['n','q2','rho']].mean(),TAB/'curve_summary.tsv')

if __name__=='__main__':main()
