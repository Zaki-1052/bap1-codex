# investigations/polycomb/code/pif_compare.py
"""Direct comparison of contact changes for partners ranked by lost acetylation or increased H3K27me3."""
from pif_test import *

def ac_splits(d):
    names=tracknames('ac','ctrl')+tracknames('ac','mut')
    assert len(names)==10
    for kind in ['P7','ub']:
        select=d.panel.eq(kind)
        ids=d.loc[select,'id']
        if kind=='P7':
            v=pd.read_parquet(LIN/'loci/local.parquet',columns=['index_anchor',*names],use_threads=False).set_index('index_anchor')
        else:
            v=fetch('ub','local',columns=['row',*names]).set_index('row')
        y=np.log2(1+v.loc[ids,names].to_numpy(float))
        a=y[:,5:]-y[:,:5]
        np.testing.assert_allclose(a.mean(axis=1),d.loc[select,'ac_d'],atol=1e-6)
        for tag,columns in [('before',[0,1,2]),('after',[3,4])]:
            d.loc[select,'ac_'+tag]=a[:,columns].mean(axis=1)
            d.loc[select,'baseline_'+tag]=y[:,columns].mean(axis=1)
    return d

def contrast_score(m,chosen,other):
    a=m[chosen]
    b=m[other]
    q=np.log2(a.mean(axis=0)/b.mean(axis=0))
    assert np.isfinite(q).all()
    return dict(oe=q[0],same=q[0]-q[2],bait=q[0]-q[3],partner=q[0]-q[4],coverage=q[5],
                avg_log=(np.log2(a[:,0]+1)-np.log2(b[:,0]+1)).mean(axis=0))

def contrasts(d,m):
    out=[];check=[];traces=[]
    for panel,q in d.groupby('panel'):
        sz=q.groupby('cluster').cluster.transform('size')
        v=q[sz>=2].copy()
        for score in ['ac_d','ac_before','ac_after']:
            u=v.sort_values(['cluster',score,'partner'])
            w=v.sort_values(['cluster','me3_d','partner'])
            high=u.drop_duplicates('cluster',keep='first')
            low=u.drop_duplicates('cluster',keep='last')
            me_high=w.drop_duplicates('cluster',keep='last')
            me_low=w.drop_duplicates('cluster',keep='first')
            assert all(np.array_equal(high.cluster,t.cluster) for t in [low,me_high,me_low])
            keep=(high[score].to_numpy()<low[score].to_numpy())&(me_high.me3_d.to_numpy()>me_low.me3_d.to_numpy())
            ac_change=high[score].to_numpy()
            me_change=me_high.me3_d.to_numpy()
            filters={'all':keep,'ac':keep&(ac_change<-.5),'other':keep&(ac_change>=-.5),'me3':keep&(me_change>1)}
            if score!='ac_d':filters={'ac':filters['ac']}
            for group,take in filters.items():
                i,j,k,l=[a.index.to_numpy()[take] for a in [high,low,me_high,me_low]]
                if len(i)==0:
                    print('no comparable promoters',panel,score,group)
                    continue
                chrom=d.chrom.to_numpy()[i]
                levels=np.unique(chrom)
                context=dict(panel=panel,score=score,subset=group,n=len(i),n_chrom=len(levels),n_sites=d.loc[i,'id'].nunique(),same_choice=(i==k).sum(),different=(i!=k).sum(),opposite=(i==l).sum())
                if group=='ac':
                    traces.append(pd.DataFrame(dict(panel=panel,score=score,cluster=d.cluster.loc[i],lower_ac=d.key.loc[i].to_numpy(),higher_ac=d.key.loc[j].to_numpy(),
                        higher_me3=d.key.loc[k].to_numpy(),lower_me3=d.key.loc[l].to_numpy(),lower=d.loc[i,score].to_numpy(),higher=d.loc[j,score].to_numpy())))
                for pred in ['ac_c','ac_d','ac_before','ac_after','baseline_before','baseline_after','me3_d','ub_d','atac_d','ring_d','pc_d','sum_d','k36me2_d','distance','e_ac_d']:
                    a=q.loc[i,pred].to_numpy();b=q.loc[j,pred].to_numpy()
                    usable=np.isfinite(a+b)
                    check.append({**context,'feature':pred,'n_valid':usable.sum(),'lower_group':a[usable].mean(),'higher_group':b[usable].mean(),
                        'n_lower':(a<b).sum(),'n_higher':(a>b).sum(),'difference':(a[usable]-b[usable]).mean()})
                def both(use):
                    x=contrast_score(m,i[use],j[use])
                    y=contrast_score(m,k[use],l[use])
                    return {name:{'ac':x[name],'me3':y[name],'direct':x[name]-y[name]} for name in x}
                t=both(np.ones(len(i),bool))
                subs=[both(chrom!=c) for c in levels] if len(levels)>=3 else []
                for readout,a in t.items():
                    for indicator,r in a.items():
                        vals=[aggregate(z[readout][indicator]) for z in subs]
                        extra=jack(vals,aggregate(r)) if vals else {}
                        out.append({**context,'readout':readout,'indicator':indicator,**age_effects(r),**extra})
    return pd.DataFrame(out),pd.DataFrame(check),pd.concat(traces,ignore_index=True)

def main(scope):
    d,matrices=load(scope)
    d=ac_splits(d)
    a,b,c=contrasts(d,matrices['ice'])
    for name,table in [('direct',a),('ac_splits',b),('ac_choices',c)]:
        write(table,TAB/f'pif_{name}_{scope}.tsv.gz')
    print(a.query("readout=='oe' and score=='ac_d'")[['panel','subset','indicator','n','n_sites','same_choice','early_effect','adult_effect','adult_low','adult_high','jack_adult_low','jack_adult_high']].round(3).to_string(index=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('scope',choices=list(SCOPE)+['all'])
    main(parser.parse_args().scope)
