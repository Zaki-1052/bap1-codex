# investigations/nanopore/check_match.py
"""Reconstruct the key sign comparison directly using pandas joins, with quality and motif diagnostics."""
from time import monotonic
from data import np,pd,TAB,write,read,profiles
from regions import SPLITS
from design import MICE
import tails

SETS=['both','opposed','Astrong']
MEASURE=['T','H','M','fail','missing','depth']
TESTS=['other10','strict','self5']


def raw_levels(d,profile):
    """Independent conversion from the seven-count arrays to rates."""
    words,rev,scores,limits=profile
    x=scores[-2,d['words']]-scores[-1,d['words']]
    a,t=x[:,0],x[:,2]
    high=(a<0).astype(int)
    flags={'both':(abs(a)>=1)&(np.sign(a)*t>=.5),
           'opposed':(abs(a)>=1)&(np.sign(a)*t<=-.5),'Astrong':abs(a)>=2}
    matrix=d['raw'].astype('f8')
    n0=matrix[:,:,:,:3].sum(3)
    assert np.min(n0)>=5
    qc=(n0.min(axis=(1,2))>=8)&(scores[0,d['words'],-1]<0)&~limits[d['words']]
    levels=[]
    for i in range(2):
        calls=matrix[:,2*i]+matrix[:,2*i+1]
        valid=calls[:,:,:3].sum(-1)
        modified=calls[:,:,:2].sum(-1)
        failed=calls[:,:,4]/(calls[:,:,4]+valid)
        qc&=failed.max(1)<=.15
        rejected=calls[:,:,3:].sum(-1)/calls.sum(-1)
        y=np.stack([100*modified/valid,100*calls[:,:,0]/valid,100*calls[:,:,1]/valid,
                    100*failed,100*rejected,valid],axis=-1)
        j=np.arange(len(calls))
        levels.append((y[j,high],y[j,1-high]))
    return flags,qc,levels


def table(d,select,loss,values,other,test):
    a,b=values
    e,f=other
    target=(a+b)/2
    ref=(e+f)/2
    cov=target if test=='self5' else ref
    n=20 if test=='self5' else 10
    frame=pd.DataFrame(dict(word=d['words'][select],arm=loss[select].astype('i1'),
                            region=d['region'][select],avg_T=target[select,0],avg_H=target[select,1],
                            other_T=ref[select,0],other_H=ref[select,1]))
    for j,name in enumerate(['binT','binH']):
        # Fractions are rational with known positive depths, stabilize only exact boundaries.
        frame[name]=np.minimum((cov[select,j]*n/100+1.e-10).astype('i4'),n-1)
    for j,name in enumerate(MEASURE):
        frame[name+'_hi']=a[select,j]
        frame[name+'_lo']=b[select,j]
    for variable in ['T','H','M','fail','missing']:
        diff=frame[variable+'_hi']-frame[variable+'_lo']
        frame[variable+'_gap']=diff
        if variable in ['T','H']:
            frame[variable+'_gt']=(diff>1.e-10).astype(int)
            frame[variable+'_lt']=(diff< -1.e-10).astype(int)
            frame[variable+'_eq']=(abs(diff)<=1.e-10).astype(int)
    keys=['word','binT','binH']
    n_by=frame.groupby([*keys,'arm']).size().unstack(fill_value=0)
    n_by.columns=['n0','n1']
    n_by['combined']=n_by.min(axis=1)
    supported=frame.join(n_by[n_by.combined>0],on=keys,how='inner',validate='m:1')
    w=supported.combined/np.where(supported.arm==0,supported.n0,supported.n1)
    supported=supported.assign(w=w)
    for (col1,col2) in [('fail','fails'),('missing','all_excluded')]:
        for sign in ['hi','lo']:
            # Missing calls have unknown T. Start with none modified and profile the extra mass.
            supported[col2+'_min_'+sign]=(1.-supported[col1+'_'+sign]/100.)*supported['T_'+sign]
    cols=[v for v in supported if v not in [*keys,'arm','region','n0','n1','w','combined']]
    summaries={}
    for j,arm in enumerate(['gain','loss']):
        sub=supported[supported.arm==j]
        weights=sub.w.to_numpy()
        assert abs(weights.sum()-n_by.combined.sum())<1.e-7
        result=dict(base=(frame.arm==j).sum(),n=len(sub),tiles=sub.region.nunique(),motifs=sub.word.nunique(),
                    target_weight=n_by.combined.sum(),effective=weights.sum()**2/(weights@weights))
        for field,value in zip(cols,np.average(sub[cols].to_numpy(),axis=0,weights=weights)):
            result[field]=value
            if field.endswith(('_gt','_eq','_lt')):result[field+'_n']=sub[field].sum()
        for m in ['T','H']:
            assert sum(result[f'{m}_{k}_n'] for k in ['gt','lt','eq'])==len(sub)
        summaries[arm]=result
    # Bound the difference of high-low gaps. The broad version allows independent omitted states.
    # The narrower version assumes a common missing T rate for each strand within a matched cell,
    # but permits these two rates to differ and to vary freely across sequence and chemistry cells.
    masses=supported.groupby(keys,sort=True).combined.first()
    means=[supported[supported.arm==j].groupby(keys,sort=True)[cols].mean() for j in [0,1]]
    assert means[0].index.equals(means[1].index) and means[0].index.equals(masses.index)
    diff=means[0]-means[1]
    bounds={}
    for field,kind in [('fail','fails'),('missing','all_excluded')]:
        base=diff[kind+'_min_hi']-diff[kind+'_min_lo']
        lower=base+np.minimum(0,diff[field+'_hi'])-np.maximum(0,diff[field+'_lo'])
        upper=base+np.maximum(0,diff[field+'_hi'])-np.minimum(0,diff[field+'_lo'])
        free_lower=base-means[0][field+'_lo']-means[1][field+'_hi']
        free_upper=base+means[0][field+'_hi']+means[1][field+'_lo']
        for name,val in [('common_min',lower),('common_max',upper),('free_min',free_lower),('free_max',free_upper)]:
            bounds[kind+'_'+name]=np.average(val,weights=masses)
    return summaries,bounds


def run():
    profile=profiles()
    d=tails.get()
    flags,qc,mouse=raw_levels(d,profile)
    prior=read(TAB/'balance_omissions.tsv.gz',dtype={'split':str})
    prior=prior[(prior.omit==0)&(prior.panel=='reserved')].set_index(['sample','split','method','arm'])
    out=[]
    bounds=[]
    for i,sample in enumerate(MICE):
        for key in SPLITS:
            t=monotonic()
            loss=d['groups']['loss',key]
            gain=d['groups']['gain',key]
            use=(d['chrom']>=5)&(gain|loss)
            for selection in SETS:
                for test in TESTS:
                    if selection=='Astrong' and test!='other10':continue
                    ok=use&flags[selection]
                    if test=='strict':ok&=qc
                    summaries,limits=table(d,ok,loss,mouse[i],mouse[1-i],test)
                    info=dict(sample=sample,split=key,subset=selection,method=test)
                    for arm,result in summaries.items():
                        if test in ['other10','self5']:
                            row=prior.loc[(sample,key,test,arm)]
                            for k in ['T','H','M','fail']:
                                np.testing.assert_allclose(row[selection+'_'+k],result[k+'_gap'],atol=1.e-8)
                            np.testing.assert_allclose(row[selection+'_n'],result['target_weight'],atol=1.e-8)
                        out.append(dict(**info,arm=arm,**result))
                    gap=summaries['gain']['T_gap']-summaries['loss']['T_gap']
                    bounds.append(dict(**info,gap=gap,**limits))
            print(sample,key,'direct matches verified',round(monotonic()-t,1),flush=True)
    z=pd.DataFrame(out)
    w=pd.DataFrame(bounds)
    write(z,TAB/'balance_direct.tsv',float_format='%.10g')
    write(w,TAB/'balance_bounds.tsv',float_format='%.10g')
    print(z.groupby(['subset','method','arm'])[['base','n','effective','target_weight','T_hi','T_lo','T_gap',
          'H_gap','T_gt','T_lt','T_eq','avg_T','avg_H','other_T','other_H','fail_gap']].mean().round(3).to_string())
    print(w.groupby(['subset','method']).mean(numeric_only=True).round(3).to_string())


if __name__=='__main__':run()
