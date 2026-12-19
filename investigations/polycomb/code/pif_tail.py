# investigations/polycomb/code/pif_tail.py
"""Exploratory large shifts and local contact controls, using thresholds from the training comparison."""
from pif_test import *

def run(scope):
    d,y=load(scope)
    out=[]
    for panel,q in d.groupby('panel'):
        for score in ['me3_d','ac_d','ub_d']:
            i,j=assignments(q,score)
            # Orient each contrast toward higher me3, higher ub or lower ac in mutants.
            if score=='ac_d':i,j=j,i
            top=d.loc[i].reset_index(drop=True)
            tests={
                'me3_d':{'gt1':top.me3_d.gt(1),'gt1_ac_loss':top.me3_d.gt(1)&top.ac_d.lt(-.5),
                           'gt1_ub_gain':top.me3_d.gt(1)&top.ub_d.gt(.5),'gt1_Ring':top.me3_d.gt(1)&top.ring_d.gt(.5)},
                'ac_d':{'lower_than_m1':top.ac_d.lt(-1),'lower_than_m05':top.ac_d.lt(-.5)},
                'ub_d':{'greater_than_05':top.ub_d.gt(.5)}
            }
            for name,mask in tests[score].items():
                h,l=i[mask],j[mask]
                chrom=d.chrom.to_numpy()[h]
                levels=np.unique(chrom)
                v=dict(panel=panel,score=score,subset=name,n_total=len(i),n=mask.sum(),n_chrom=len(levels),n_sites=d.loc[h,'id'].nunique())
                if len(h)==0:
                    out.append({**v,'method':'none','readout':'none'})
                    continue
                for label in ['me3_d','ub_d','ac_d','atac_d','ring_d','pc_d','k36me2_d']:
                    v[label+'_high']=d.loc[h,label].mean()
                    v[label+'_low']=d.loc[l,label].mean()
                for method in ['ice','raw']:
                    a,b=y[method][h],y[method][l]
                    for f in ['oe','relative_same','relative_bait','relative_partner','avg_log']:
                        # Sparse single pixels can be absent across an entire subset. Test 3x3 only.
                        def calc(x,z):
                            if f=='avg_log':return (np.log2(1+x[:,0])-np.log2(1+z[:,0])).mean(axis=0)
                            hi=x.mean(axis=0);lo=z.mean(axis=0)
                            result=hi[0]/lo[0]
                            if f!='oe':
                                bg=F.index(f.replace('relative','bg'))
                                result*=lo[bg]/hi[bg]
                            assert (result>0).all() and np.isfinite(result).all()
                            return np.log2(result)
                        t=calc(a,b)
                        extra={}
                        if len(levels)>=3:
                            vals=[aggregate(calc(a[chrom!=ch],b[chrom!=ch])) for ch in levels]
                            extra=jack(vals,aggregate(t))
                        out.append({**v,'method':method,'readout':f,**age_effects(t),**extra})
    z=pd.DataFrame(out)
    write(z,TAB/f'pif_large_{scope}.tsv.gz')
    print(z.query("method=='ice' and readout=='oe'")[['panel','score','subset','n','n_sites','n_chrom','early_effect','adult_effect','adult_low','adult_high','jack_adult_low','jack_adult_high']].round(3).to_string(index=False))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('scope',choices=list(SCOPE)+['all'])
    run(parser.parse_args().scope)
