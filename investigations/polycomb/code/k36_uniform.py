# investigations/polycomb/code/k36_uniform.py
"""Challenge the spatially constant additive model in held libraries at low K36-to-K27 ratios."""
from k36_sensitivity import *
from itertools import combinations

def run():
    p=pd.read_parquet(FOLDER/'public_windows.parquet',use_threads=False)
    r=p[p.region.eq('reference')&p.clean&~p.overlaps_ub].copy().reset_index(drop=True)
    assert r.quiet.sum()==1477
    p21=read(TAB/'matlik_pairs.tsv').query("stage=='P21'").ip
    public=r[p21].mean(axis=1)
    calibration=r.quiet&public.ge(public[r.quiet].quantile(.9))
    assert calibration.sum()==148
    others=~calibration
    h=arr(r,'me3')
    x=arr(r,'k36me3')
    d=group_sites()
    hc=arr(d[d.tag.eq('both')],'me3')
    xc=arr(d[d.tag.eq('both')],'k36me3')
    records=[]
    for gt,label in enumerate(['ctrl','mut']):
        for code,(a,b) in enumerate([([0,1],[2,3]),([2,3],[0,1])]):
            htrain=h[:,gt,a].mean(axis=1)
            hcheck=h[:,gt,b].mean(axis=1)
            h0=hcheck[calibration].mean()
            x0=x[calibration,gt].mean(axis=0)
            scale=x0/h0
            np.testing.assert_allclose(scale,read(TAB/'specificity_empirical.tsv').query("mark=='k36me3' and half==(1-@code) and gt==@label").upper,rtol=1e-7)
            for ids in combinations(range(6),3):
                if max(ids)<3 or min(ids)>=3:continue
                held=[j for j in range(6) if j not in ids]
                v=x[:,gt,list(ids)].mean(axis=1)
                ratio=v/np.maximum(htrain,.01)
                for area,mask in [('reference',others),('quiet',others&r.quiet)]:
                    strong=mask&pd.Series(htrain).ge(np.quantile(htrain[mask],.75))
                    for quant in [.05,.10,.25,.50]:
                        low=strong&pd.Series(ratio).le(np.quantile(ratio[strong],quant))
                        hmean=hcheck[low].mean()
                        assert low.sum()>10 and hmean>0
                        xmean=x[low,gt].mean(axis=0)
                        for j in held:
                            alpha=xmean[j]/hmean
                            maximum=alpha/scale[j]
                            worst=alpha*hc[:,gt,b].mean()
                            case=xc[:,gt,j].mean()
                            records.append([label,code,area,quant,','.join(str(k+1) for k in ids),j+1,
                                  low.sum(),int(r.loc[low,'chrom'].nunique()),hmean,xmean[j],scale[j],alpha,maximum,case,worst])
    t=pd.DataFrame(records,columns=['gt','half','panel','quantile','pick','target','n','chroms','held_H','held_X','calibration','limit','fraction','case_level','allowed_at_case'])
    write(t,TAB/'specificity_holdout_bounds.tsv.gz')
    # Align both orientations to summarize the scale in use. Subsets and assignments overlap strongly.
    pooled=t.groupby(['gt','half','panel','quantile','target']).mean(numeric_only=True).reset_index()
    write(pooled,TAB/'specificity_holdout_means.tsv')
    key=pooled.groupby(['gt','panel','quantile'])
    print(key[['n','chroms','calibration','limit','fraction','case_level','allowed_at_case']].mean().round(4).to_string())
    print('range over library and split means')
    print(key.fraction.agg(['min','max']).round(4).to_string())
    print('mean shift among the 17:',(xc[:,1]-xc[:,0]).mean())
if __name__=='__main__':run()
