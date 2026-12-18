# investigations/acquisition/ageweights.py
"""Recover the fine quadratic matching weights for same-CpG validation and biological interpretation."""
from calibrate import *


def main():
    fields=columns()+['gc']+[f'cov{j}' for j in range(16)]
    x=pd.concat([load(c,fields).query('clean and n>=5') for c in AUTO],ignore_index=True)
    assert len(x)==read(TAB/'tiles.tsv').primary.sum()
    target=read(TAB/'calibrated_splits.tsv').query("model=='quadratic' and match=='fine' and arm!='loss_minus_gain'")
    sets=[]
    for info,frame,z,arm,c,design,y,test in datasets(x):
        features=inputs(frame,z,arm,design)
        q=predict(features,y,c,'quadratic')
        b=outcomes(frame,z,test,y,q)
        stratum=strata(b,['pred_total','pred_hmc','pred_span'],2.5)
        # Direct two-group formulation. Each matched stratum has mass min(n0,n1).
        sz=np.stack([np.bincount(stratum[arm==v],minlength=1+stratum.max()) for v in range(2)])
        count=np.minimum(sz[0],sz[1])
        w=count[stratum]/sz[arm,stratum]/count.sum()
        for j,name in enumerate(['gain','loss']):
            i=(arm==j)&(w>0)
            np.testing.assert_allclose(w[i].sum(),1.)
            chosen=(target.early==info['early'])&(target.late==info['late'])&(target.held_sex==info['held_sex'])&(target.arm==name)
            rep=target.loc[chosen,b.columns]
            assert len(rep)==1
            mean=w[i]@b.loc[i].to_numpy(float)
            np.testing.assert_allclose(mean,rep.iloc[0].to_numpy(float),atol=1.e-6,rtol=1.e-8)
            out=frame.loc[i,['chrom','start','wide','n']].copy()
            out=out.assign(arm=name,weight=w[i],stratum=stratum[i],**info)
            sets.append(out)
        print(info,len(frame),count.sum(),flush=True)
    a=pd.concat(sets,ignore_index=True)
    p=TAB/'age_weights.parquet'
    a.to_parquet(p,compression='zstd',index=False)
    print('weight rows',len(a),hash_file(p),flush=True)


if __name__=='__main__':main()
