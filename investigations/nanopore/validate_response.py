# investigations/nanopore/validate_response.py
"""Independently re-fit selected coefficients and held-out prediction by direct site residuals."""
from time import monotonic
from data import np,pd,read,write,TAB,profiles
from regions import SPLITS
from phenotype import matrix,score_external,ALL
from response_summary import MAIN,baseline
import tails


def check(group,key,d,profile,expected):
    idx=np.flatnonzero(d['groups'][group,key])
    ext=score_external(d,idx,profile)
    values=matrix(d,idx,key,ext)
    # Directly reconstruct the DNMT3A term from the raw four libraries and the two orientations.
    sequence=profile[2]
    code=d['words'][idx]
    dA=sequence[-2,:,0]-sequence[-1,:,0]
    source=d['raw'][idx].astype('f8')
    def polarity(b):
        count=source[:,b]+source[:,b+1]
        rate=(count[:,:,0]+count[:,:,1])/count[:,:,:3].sum(axis=2)
        return (rate[:,0]-rate[:,1])*10*dA[code]/np.sqrt((dA*dA).mean())
    np.testing.assert_allclose((polarity(0)+polarity(2))/2,values[:,ALL.index('A_align')],atol=1.e-12)
    a,b=map(int,key)
    ctrls=[2-a,4-a,10-b,12-b]
    lab=d['lab'][idx].astype('f8')
    y=100*lab[:,:,2]/(lab[:,:,2]+lab[:,:,3])
    contrast=y[:,np.array(ctrls)+4]-y[:,ctrls]
    np.testing.assert_allclose(contrast[:,2:],values[:,[ALL.index('total_adult_'+sex) for sex in 'FM']],atol=1.e-10)
    np.testing.assert_allclose(contrast[:,:2],values[:,[ALL.index('total_P12_'+sex) for sex in 'FM']],atol=1.e-10)
    covariates=baseline('primary','quality')
    x=values[:,[ALL.index(v) for v in covariates+MAIN]]
    z=pd.DataFrame(np.column_stack([x,contrast[:,2:]]))
    labels=d['region'][idx]
    means=z.groupby(labels,sort=False).transform('mean')
    sizes=z[0].groupby(labels,sort=False).transform('size')
    m=(z-means).to_numpy()/np.sqrt(sizes.to_numpy()[:,None])
    x0,y0=m[:,:-2],m[:,-2:]
    coeff=np.linalg.lstsq(x0,y0,rcond=None)[0][-2:]
    rows=expected[(expected.group==group)&expected.split.eq(key)&expected.outcome.eq('total_adult')&
                  expected.version.eq('primary')&expected.model.eq('quality')]
    compare=rows.pivot(index='variable',columns='sex',values='value').loc[MAIN,['F','M']].values
    np.testing.assert_allclose(coeff,compare,atol=1.e-8)
    baseline_sse=0.
    full_sse=0.
    test_y=y0.mean(1)
    for k in range(5):
        out=(d['chrom'][idx]-1)%5==k
        for reduced in [True,False]:
            design=x0[:,:-2] if reduced else x0
            b=np.linalg.lstsq(design[~out],test_y[~out],rcond=None)[0]
            error=test_y[out]-design[out]@b
            if reduced:baseline_sse+=error@error
            else:full_sse+=error@error
    scale=test_y@test_y
    return dict(group=group,split=key,sites=len(idx),max_coefficient_error=np.max(np.abs(coeff-compare)),
                base=100.*(1-baseline_sse/scale),plus_strand=100.*(1-full_sse/scale),
                increment=100.*(baseline_sse-full_sse)/scale)


def main():
    d=tails.get()
    profile=profiles()
    individual=read(TAB/'phenotype_individual.tsv.gz',dtype={'split':str})
    estimates=read(TAB/'phenotype_predict.tsv.gz')
    results=[]
    for group in ['gain_both','loss_ac_loss']:
        start=monotonic()
        rows=[check(group,k,d,profile,individual) for k in SPLITS]
        columns=['base','plus_strand','increment']
        observed=pd.DataFrame(rows)[columns].mean()
        expected=estimates[(estimates.group==group)&estimates.outcome.eq('total_adult')&estimates.version.eq('primary')&
                           estimates['sample'].eq('mean')&estimates.model.eq('quality')].set_index('model_score')
        np.testing.assert_allclose(observed.to_numpy(),expected.loc[columns,'value'].to_numpy(),atol=1.e-8)
        results.extend(rows)
        print(group,observed.to_dict(),round(monotonic()-start,1),'s',flush=True)
    write(pd.DataFrame(results),TAB/'validate_prediction.tsv')


if __name__=='__main__':main()
