# investigations/architecture/code/separations.py
"""Which numerator or denominator carries the 5hmCG signal?"""
from conditional import *
from contact import packed

def run():
    d,a,e,M,b=features()
    ref=read('public_u10_near.tsv.gz').set_index('idx').loc[d.index]
    terms={'control_age_hmc':e['hmc']['controlAge'],'hmc_interaction':e['hmc']['interaction'],'adult_hmc':e['hmc']['adult'],
           'pc_interaction':e['pc']['interaction'],'adult_pc':e['pc']['adult'],'control_age_pc':e['pc']['controlAge']}
    checks=[];rows=[];detail={}
    for label,regions in [('all',BINS[AUT]),('common',d)]:
        i=d.index.to_numpy(); j=regions.index.to_numpy()
        delta=np.abs(np.subtract.outer(d.center.to_numpy(),regions.center.to_numpy()))//SIZE
        c=BINS.chrom.to_numpy()
        delta[c[i,None]!=c[None,j]]=999
        masks={'self':delta==0,'adjacent':delta==1,'second':delta==2,'middle':(delta>=3)&(delta<10),'long':(delta>=10)&(delta<999)}
        # 2× self because either end of a within-bin contact is in the anchor.
        for source,ages in [('B',('B14','B56')),('F',('F14','F56'))]:
            ratios=[]
            for age in ages:
                x=full(packed(age))[np.ix_(i,j)]
                amounts={k:(x*v).sum(axis=1) for k,v in masks.items()}
                amounts['self']*=2
                assert amounts['middle'].min()>0
                den=amounts['adjacent']+amounts['second']+amounts['middle']
                signals={'long_near':np.log2(amounts['long']/den)}
                if label=='common':np.testing.assert_allclose(signals['long_near'],ref[age],atol=1.e-8)
                for k,v in amounts.items():
                    if k=='middle':continue
                    r=np.full(len(v),np.nan)
                    use=v>0
                    r[use]=np.log2(v[use]/amounts['middle'][use])
                    signals[k]=r
                ratios.append(pd.DataFrame(signals,index=d.index))
            pred=ratios[1]-ratios[0]
            checks.append([source,label,pred.notna().all(axis=1).sum(),pred['long_near'].corr(pred['long'])])
            for k in pred:detail[label+'_'+source+'_'+k]=pred[k]
            for outcome,y in terms.items():
                for adjustment,ctrl in [('raw',None),('adjusted',np.column_stack([covariates(d)['base'],a.mature.to_numpy()]))]:
                    for model,cols in [('near_vs_long',['long_near']),('joint',['self','adjacent','second','long'])]+[(k,[k]) for k in ['self','adjacent','second','long']]:
                        # Match the region support across all explanatory variables.
                        keep=np.isfinite(y)&pred.notna().all(axis=1).to_numpy()
                        A=None if ctrl is None else ctrl[keep]
                        X=residual(z(pred[cols].to_numpy()[keep]),A)
                        Y=residual(y[keep],A)
                        beta=np.linalg.lstsq(X,Y,rcond=None)[0]
                        r2=1-((Y-X@beta)**2).sum()/(Y@Y)
                        for n,col in enumerate(cols):
                            xx=residual(X[:,n],np.delete(X,n,axis=1))
                            yy=residual(Y,np.delete(X,n,axis=1))
                            rows.append([source,label,outcome,adjustment,model,col,len(yy),beta[n],np.mean(z(xx)*z(yy)),r2])
    t=pd.DataFrame(rows,columns=['source','partners','outcome','adjustment','model','term','n','beta','r','r2_model'])
    print(checks)
    print(t.query("partners=='all' and outcome=='hmc_interaction' and source=='B'").round(4).to_string(index=False))
    write(t,'separation_effects.tsv')
    write(pd.DataFrame(detail,index=d.index).reset_index(),'separation_values.tsv.gz')
if __name__=='__main__':run()
