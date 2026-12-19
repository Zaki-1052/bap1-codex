# investigations/nanopore/calibration_bounds.py
"""How large must uniform call error be to invert H or H-share order in normal-loss comparisons?"""
import numpy as np
import pandas as pd
from data import AUTO,TAB,read,write
from summarize import interval
from design import MICE
from regions import SPLITS


def calculate(high_t,low_t,high_h,low_h,reference):
    dt=high_t-low_t
    dh=high_h-low_h
    diff=high_h*low_t-low_h*high_t
    assert np.max(dt)<0 and np.max(dh)<0 and np.min(diff)>0
    # The sign of the corrected H share is the sign of diff - a*dh + b*dt.
    # When dt<0 the worst case at fixed a occurs at b=a.
    assert np.min(dh-dt)>0
    critical=diff/(dh-dt)
    assert np.min(critical)>0 and np.max(critical/np.minimum(low_t,high_t))<1.
    cross=high_h*low_t-low_h*high_t
    np.testing.assert_allclose(cross-critical*dh+critical*dt,0,atol=1.e-10)
    result={'observed_H_gap':dh,'observed_T_gap':dt,'observed_share_gap':100*diff/(high_t*low_t),
            'lambda_to_zero':dh/dt,'minimum_false_T_to_zero':critical}
    for name,(a,b) in reference.items():
        assert 0<=b<=a and a<np.min(high_t)
        result[name+'_share_cross_product']=diff-a*dh+b*dt
        result[name+'_worst_share_cross_product']=diff-a*dh+a*dt
        result[name+'_amount_expression']=dh-(1.1-b)/(98.1-a)*dt
    return result


def validate():
    # Test the affine identities on hypothetical probabilities. These are not fitted correction parameters.
    rng=np.random.default_rng(73992)
    for _ in range(100):
        e=np.stack(
            [rng.dirichlet(row) for row in np.eye(3)*20+np.ones((3,3))])
        z=rng.dirichlet(np.ones(3),size=8)
        observ=z@e
        matrix=np.array([[e[1,1:].sum()-e[0,1:].sum(),e[2,1:].sum()-e[1,1:].sum()],
                         [e[1,2]-e[0,2],e[2,2]-e[1,2]]])
        base=np.array([e[0,1:].sum(),e[0,2]])
        assert np.linalg.det(matrix)>0 and matrix[0,0]>0
        h=z[:,2]
        t=z[:,1:].sum(1)
        fit=base+np.column_stack([t,h])@matrix.T
        np.testing.assert_allclose(fit,np.column_stack([observ[:,1:].sum(1),observ[:,2]]),atol=1.e-12)
        adjusted=fit-base
        determinant=adjusted[::2,1]*adjusted[1::2,0]-adjusted[1::2,1]*adjusted[::2,0]
        np.testing.assert_allclose(determinant,np.linalg.det(matrix)*(h[::2]*t[1::2]-h[1::2]*t[::2]),atol=1.e-12)
        dc=fit[::2]-fit[1::2]
        np.testing.assert_allclose(dc[:,1]-(matrix[1,0]/matrix[0,0])*dc[:,0],
                                   np.linalg.det(matrix)/matrix[0,0]*(h[::2]-h[1::2]),atol=1.e-12)
    print('100 synthetic confusion matrices passed the two affine identities')


def main():
    validate()
    wga=read(TAB/'wga_controls.tsv',dtype={'gc_upper':str})
    ctrl=wga[wga.standard=='both'].set_index('gc_upper')
    references={name:(ctrl.at[b,'modified_per_100'],ctrl.at[b,'H_per_100']) for name,b in [
        ('all','all'),('highGC','>70'),('lowerGC','≤70')]}
    print('reference checks',references)
    pairs=read(TAB/'pairs_chrom.tsv.gz',dtype={'split':str})
    x=pairs[(pairs.feature=='TM')&pairs.group.eq('loss')]
    rows=[]
    report=[]
    for kind in ['dyad','strand']:
        subset=x[x.kind==kind].set_index(['sample','split','chrom'])
        frame=subset.reindex(pd.MultiIndex.from_product([MICE,SPLITS,AUTO]))
        assert frame.notna().all().all()
        z=frame[['weight','T_high','T_low','H_high','H_low']].values.reshape(2,4,19,5)
        totals=z.sum(2,keepdims=True)
        a=np.concatenate([totals,totals-z],axis=2)
        levels=100*a[:,:,:,1:]/a[:,:,:,0,None]
        vals=calculate(*np.moveaxis(levels,-1,0),references)
        for field,out in vals.items():
            report.append(dict(kind=kind,quantity=field,**interval(out.mean(axis=0))))
            for i,m in enumerate(MICE):
                for j,key in enumerate(SPLITS):
                    rows.append(dict(kind=kind,quantity=field,sample=m,split=key,value=out[i,j,0]))
    summary=pd.DataFrame(report)
    write(summary,TAB/'calibration_bounds.tsv',float_format='%.10g')
    write(pd.DataFrame(rows),TAB/'calibration_splits.tsv',float_format='%.10g')
    print(summary.round(4).to_string(index=False))


if __name__=='__main__':main()
