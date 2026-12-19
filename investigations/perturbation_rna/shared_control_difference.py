#!/usr/bin/env python
# research/investigations/perturbation_rna/shared_control_difference.py
"""Welch contrast of two perturbation effects with shared control libraries."""
import numpy as np
from scipy.stats import t


def difference(score_a,score_b,control_a,treated_a,control_b,treated_b):
    control_a=list(control_a);control_b=list(control_b)
    treated_a=list(treated_a);treated_b=list(treated_b)
    assert not set(treated_a)&set(control_a+control_b+treated_b)
    assert not set(treated_b)&set(control_a+control_b)
    shared=sorted(set(control_a)&set(control_b))
    a_only=sorted(set(control_a)-set(shared))
    b_only=sorted(set(control_b)-set(shared))
    design=dict(n_shared_control=len(shared),n_control_a=len(control_a),n_control_b=len(control_b),
                n_treated_a=len(treated_a),n_treated_b=len(treated_b))
    if shared:
        np.testing.assert_allclose(score_a.loc[shared],score_b.loc[shared],atol=1e-8)
    groups=[(score_a.loc[treated_a],1/len(treated_a)),(score_b.loc[treated_b],-1/len(treated_b)),
            (score_a.loc[a_only],-1/len(control_a)),(score_b.loc[b_only],1/len(control_b)),
            (score_a.loc[shared],1/len(control_b)-1/len(control_a))]
    effect=sum(coef*values.sum() for values,coef in groups)
    direct=score_a.loc[treated_a].mean()-score_a.loc[control_a].mean()-(
        score_b.loc[treated_b].mean()-score_b.loc[control_b].mean())
    assert np.isclose(effect,direct)
    variance=[]
    for values,coef in groups:
        if len(values)==0 or coef==0:
            continue
        if len(values)<2:
            return dict(effect=effect,ci_low=np.nan,ci_high=np.nan,welch_df=np.nan,**design)
        variance.append((coef**2*len(values)*values.var(ddof=1),len(values)-1))
    values,df=np.array(variance).T
    total=values.sum()
    if total<=0:
        return dict(effect=effect,ci_low=np.nan,ci_high=np.nan,welch_df=np.nan,**design)
    dof=total**2/np.sum(values*values/df)
    width=t.ppf(.975,dof)*np.sqrt(total)
    return dict(effect=effect,ci_low=effect-width,ci_high=effect+width,welch_df=dof,**design)
