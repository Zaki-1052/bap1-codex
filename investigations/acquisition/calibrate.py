# investigations/acquisition/calibrate.py
"""Use separate control pools to select, calibrate and test the adult DNA comparison."""
from balance_age import data,weighted
from trajectory import *
import sklearn
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.preprocessing import PolynomialFeatures,StandardScaler
from sklearn.pipeline import make_pipeline

SEED=90317
LEVELS=['total','hmc','P12_total']
MODES=['quadratic','trees']
SLOTS=['n','nref','gc','visible','screen_adult','screen_hmc','abs_screen','screen_early','early_hmc',
       'ring_gain','ub_gain','atac_gain','atac_loss','ring_tested','ub_tested','mc_P12','hmc_P12','total_P12']


def predict(x,y,c,kind):
    """Each predicted control level is learned on the other chromosome groups."""
    result=np.full_like(y,np.nan)
    for fold in range(5):
        keep=(c%5!=fold)
        if kind=='quadratic':
            model=make_pipeline(PolynomialFeatures(2,include_bias=False),StandardScaler(),Ridge(alpha=5.,solver='cholesky'))
            model.fit(x[keep],y[keep])
            result[~keep]=model.predict(x[~keep])
        elif kind=='trees':
            for k in range(y.shape[1]):
                model=HistGradientBoostingRegressor(max_iter=80,learning_rate=.1,max_leaf_nodes=15,
                      min_samples_leaf=90,l2_regularization=1.,early_stopping=False,random_state=SEED)
                model.fit(x[keep],y[keep,k])
                result[~keep,k]=model.predict(x[~keep])
        else:raise ValueError(kind)
    assert np.isfinite(result).all()
    return result


def datasets(x):
    for e,a in FOLDS:
        design,held=age_indices(e,a)
        refs=x[[f'total{j}' for j in design]].to_numpy(float)
        screen=refs[:,2:].mean(1)-refs[:,:2].mean(1)
        keep=np.abs(screen)>=20
        frame=x[keep].reset_index(drop=True)
        z=data(frame,e,a)
        assert np.array_equal(z.screen,screen[keep])
        arm=z.screen.lt(0).to_numpy(dtype=int)
        c=pd.Categorical(frame.chrom,categories=AUTO).codes
        assert min(c)==0 and max(c)==18
        # Hold out both control and mutant of one sex for both age comparisons.
        # Use only the complementary control of each age as a calibration outcome.
        for test in [0,1]:
            cal=1-test
            measured=held[:,test]
            adjust=held[[0,2],cal]
            fitref=design
            assert not np.intersect1d(measured,np.r_[adjust,fitref]).size
            assert not np.intersect1d(adjust,fitref).size
            y=frame[[f'total{adjust[1]}',f'hmc{adjust[1]}',f'total{adjust[0]}']].to_numpy(float)
            info=dict(early=e,late=a,held_sex=['F','M'][test],cal_early=adjust[0],cal_adult=adjust[1],
                      test_early=measured[0],test_adult=measured[2])
            yield info,frame,z,arm,c,fitref,y,measured


def inputs(frame,z,arm,fitref):
    # All predictors are available in the two screening pools or fixed sequence.
    columns=[z.screen_early,z.screen_adult,z.screen_hmc,z.early_hmc,z.abs_screen,np.log(z.n),
            np.log(z.nref),z.gc/500.,z.visible/500.,arm]
    for k in ['total','hmc','cov']:
        m=frame[[f'{k}{j}' for j in fitref]].to_numpy(float).reshape(-1,2,2)
        if k=='cov':m=np.log(m/frame.n.to_numpy()[:,None,None])
        columns.extend(np.abs(m[:,:,0]-m[:,:,1]).T)
        if k=='cov':columns.extend(m.mean(axis=2).T)
    x=np.column_stack(columns)
    assert np.isfinite(x).all()
    return x


def outcomes(frame,z,measured,y,q):
    b=z[SLOTS].copy()
    for k in METRICS:
        early,early_mut,late,late_mut=frame[[f'{k}{j}' for j in measured]].to_numpy(float).T
        for suffix,v in zip(LABELS,[early,early_mut,late,late_mut,early_mut-early,late_mut-late,
                                    late-early,late_mut-early_mut,late_mut-early_mut-late+early]):
            b[k+'_'+suffix]=v
    b['adult_down5']=b.total_adult.lt(-5)
    b['adult_up5']=b.total_adult.gt(5)
    for j,k in enumerate(LEVELS):
        b['cal_'+k]=y[:,j]
        b['pred_'+k]=q[:,j]
    b['pred_span']=np.abs(q[:,0]-q[:,2])
    b['held_span']=np.abs(b.total_normal)
    # Higher moments of unseen controls diagnose remaining distributional differences.
    for k in ['total_adult_ctrl','hmc_adult_ctrl']:
        b[k+'_sq']=b[k]**2
        for knot in ([20,40,60,80] if k=='total_adult_ctrl' else [10,20,30,40]):
            b[k+'_above'+str(knot)]=b[k].gt(knot)
    return b


def strata(z,cols,step):
    b=np.zeros(len(z),dtype='i8')
    for key in cols:
        delta={'n':5,'gc':50,'visible':100}.get(key,step)
        levels=np.floor(z[key].to_numpy()/delta).astype('i8')
        if key=='n':levels=np.digitize(z.n,[6,8,10,15,25,50])
        assert np.ptp(levels)<128
        b=b*128+(levels-levels.min())
    return np.unique(b,return_inverse=True)[1]


def main():
    print('sklearn',sklearn.__version__,flush=True)
    fields=columns()+['gc']+[f'cov{j}' for j in range(16)]
    x=pd.concat([load(c,fields).query('clean and n>=5') for c in AUTO],ignore_index=True)
    assert len(x)==read(TAB/'tiles.tsv').primary.sum()
    outputs=defaultdict(list);splits=[];support=[];models=[]
    variants={'raw':['screen_adult','screen_hmc','abs_screen','n'],
              'adult':['pred_total','pred_hmc','abs_screen','n'],
              'both':['pred_total','pred_hmc','pred_span','n'],
              'sequence':['pred_total','pred_hmc','pred_span','n','gc','visible'],
              'fine':['pred_total','pred_hmc','pred_span']}
    for meta,frame,z,arm,c,design,y,test in datasets(x):
        t=monotonic()
        features=inputs(frame,z,arm,design)
        for mode in MODES:
            q=predict(features,y,c,mode)
            b=outcomes(frame,z,test,y,q)
            used=['total_adult_ctrl','hmc_adult_ctrl','total_P12_ctrl']
            for j,k in enumerate(LEVELS):
                truth=b[used[j]].to_numpy()
                naive=z[['screen_adult','screen_hmc','screen_early'][j]].to_numpy()
                models.append(dict(**meta,mode=mode,measurement=k,naive_mse=np.mean((truth-naive)**2),
                     calib_mse=np.mean((truth-q[:,j])**2),score=1-np.mean((truth-q[:,j])**2)/truth.var()))
            v=b.to_numpy(float)
            assert np.isfinite(v).all()
            for label,cols in variants.items():
                if label=='raw' and mode!=MODES[0]:continue
                key=strata(b,cols,2.5 if label=='fine' else 5)
                est,detail=weighted(v,arm,key,c,2,np.bincount(arm))
                group=dict(**meta,model=mode,match=label)
                support.extend([{**group,**s} for s in detail])
                for u,r in [('gain',est[:,0]),('loss',est[:,1]),('loss_minus_gain',est[:,1]-est[:,0])]:
                    outputs[mode,label,u].append(r)
                    splits.append(dict(**group,arm=u,**dict(zip(b,r[0]))))
            print(meta,mode,round(monotonic()-t,1),flush=True)
    write(pd.DataFrame(splits),TAB/'calibrated_splits.tsv',float_format='%.11g')
    write(pd.DataFrame(support),TAB/'calibrated_support.tsv',float_format='%.11g')
    write(pd.DataFrame(models),TAB/'calibration_models.tsv',float_format='%.11g')
    result=[]
    for (kind,spec,arm),z0 in outputs.items():
        w=np.stack(z0)
        assert w.shape==(8,20,len(b.columns))
        a=w.mean(0)
        lo,hi=margins(a)
        for j,name in enumerate(b):
            result.append(dict(model=kind,match=spec,arm=arm,measure=name,value=a[0,j],lo=lo[j],hi=hi[j],
                       min_split=w[:,0,j].min(),max_split=w[:,0,j].max()))
    r=pd.DataFrame(result)
    write(r,TAB/'calibrated.tsv',float_format='%.11g')
    view=r.query("measure in ['pred_total','pred_hmc','total_adult_ctrl','hmc_adult_ctrl','total_normal',"
                 "'total_P12','total_adult','hmc_adult','mc_adult','total_interaction'] and arm=='loss_minus_gain'")
    print(view.pivot(index=['model','match'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':main()
