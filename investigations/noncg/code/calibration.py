# investigations/noncg/code/calibration.py
"""Check if methylation alone suffices for observed GST core/flank ratios at ATAC sites."""
from pathlib import Path
import os,argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import t
from measure import fetch,tracks,cgrates
from pilot_extract import OUT
from atac_integration import BASE as SPATIAL
from reagent_libraries import fit

RAW=Path(os.environ['RAW'])/'spatial'
SOURCE=OUT/'calibration_loci.parquet'
SCORES=['gst','ac','atac','ub','me3','k36me2','k36me3','ring']
SUPPORT=['ncg','nref','nCAC','nCTC','nCC','nCA']
MAIN=['dmCG','dCAC']
DNA=MAIN+SUPPORT+['mCG','hCG','dhCG','CAC','CA','dCA','CTC','dCTC','dCC','CC']
MORE=['ub','ac','me3','k36me2','k36me3','ring']
ZONES=['core','flank']
CONDS=['ctrl','mut']
WB=np.array([.401,3.])

def prep():
    t=pd.read_parquet(SPATIAL/'intervals.parquet').query("assay=='atac'").reset_index(drop=True)
    idx=t.id.to_numpy()
    tab=pd.read_parquet(OUT/'combined_intervals.parquet')
    q=tab[tab.feature.isin(['core','left','right'])]
    assert set(q.row)==set(idx)
    c=q[q.feature=='core'].set_index('row').loc[idx]
    assert np.array_equal(c.start,t.center-200) and np.array_equal(c.end,t.center+201)
    f=q[q.feature.isin(['left','right'])].groupby('row').sum(numeric_only=True).loc[idx]
    attr=tracks().query("stage=='adult' and role=='primary' and mark in @SCORES")
    group={m:[attr.loc[(attr.mark==m)&(attr.condition==gt),'track'].to_list() for gt in CONDS] for m in SCORES}
    assert len(group['gst'][0])==len(group['gst'][1])==7
    src={}
    for name,width in [('core',401),('near',1001),('local',4001)]:
        a=fetch('atac',name).set_index('row').loc[t.row]
        assert np.array_equal(a.center,t.center)
        src[name]=a
    def zone_averages(cols):
        core=src['core'][cols].to_numpy(dtype='f8')
        flank=(src['local'][cols].to_numpy(dtype='f8')*4001-src['near'][cols].to_numpy(dtype='f8')*1001)/3000
        assert (flank>=-1e-5).all()
        return np.stack([core,flank.clip(min=0)],axis=1)
    with np.load(Path(os.environ['WORK'])/'retained/spatial/atac.npz') as z:
        k=np.searchsorted(z['row'],t.row)
        assert np.array_equal(z['row'][k],t.row)
        ng=z['n'][k][:,[0,2]]
        pp=z['pp'][k][:,[0,2],8:].astype('f8').reshape(len(k),2,2,4,2).mean(3)/100
    nref=np.c_[src['core'].nref.to_numpy(),src['local'].nref.to_numpy()-src['near'].nref.to_numpy()]
    assert (nref>=ng).all()
    print('sites common in all 16 libraries',ng.sum(0),'reference',nref.sum(0))
    def pergt(v):return np.repeat(v[:,:,None],2,axis=2)
    arrays={'zone':np.broadcast_to(np.array([[[0],[1]]]),(len(t),2,2)),
            'ncg':pergt(ng/WB),'nref':pergt(nref/WB),'mCG':pp[:,:,:,0],'hCG':pp[:,:,:,1]}
    for name in ['mCG','hCG']:
        arrays['d'+name]=arrays[name]*arrays['nref']
    for ctx in ['CAC','CA','CTC','CC']:
        n=np.c_[c[ctx+'_n'].to_numpy(),f[ctx+'_n'].to_numpy()]
        m=np.stack([np.c_[c[ctx+'_'+gt].to_numpy(),f[ctx+'_'+gt].to_numpy()] for gt in CONDS],axis=2)
        assert (m<=pergt(n)+1e-6).all() and (m>=-1e-6).all()
        arrays['n'+ctx]=pergt(n/WB)
        # Undefined rates for regions without this context are not genuine zeros.
        # Their measured modified-site density is zero; coverage is a separate predictor.
        arrays[ctx]=np.divide(m,pergt(n),out=np.full(m.shape,np.nan),where=pergt(n)>0)
        arrays['d'+ctx]=m/pergt(np.broadcast_to(WB,n.shape))
    original={}
    for mark,(ctrl,mut) in group.items():
        assert len(ctrl)==len(mut)>0
        obs=zone_averages(ctrl+mut)
        arrays[mark]=obs.reshape(len(t),2,2,len(ctrl)).mean(3)
        if mark=='gst':
            for j,col in enumerate(ctrl+mut): original[col]=obs[:,:,j]
    a=t[['id','row','chrom','center','direction','isolated','tss_dist','cgi','wt_active_enh','protein_body','Fold']].copy()
    columns={}
    for name,v in arrays.items():
        assert v.shape==(len(t),2,2)
        for j,zone in enumerate(ZONES):
            for k,gt in enumerate(CONDS):columns[f'{zone}_{gt}_{name}']=v[:,j,k]
    for name,v in original.items():
        for j,zone in enumerate(ZONES):columns[f'{zone}_{name}']=v[:,j]
    out=pd.concat([a,pd.DataFrame(columns)],axis=1)
    out.to_parquet(SOURCE,index=False,compression='zstd')
    # Compare two independent paths for the primary aggregate signal.
    gx=pd.read_csv(OUT/'spatial_GST_libraries.tsv',sep='\t')
    gx=gx[(gx.assay=='atac')&(gx.subset=='all')&(gx.group=='loss')&(gx.stage=='adult')&(gx.role=='primary')]
    for rec in gx.itertuples():
        for zone in ZONES:
            assert np.isclose(out.loc[out.direction.eq('loss'),zone+'_'+rec.track].mean(),getattr(rec,zone),atol=1e-6)
    print('Validated',out.shape,'profile ratios from both paths')

def flatten(d,labels):
    return np.stack([d[[f'{z}_{g}_{key}' for key in labels]].to_numpy('f8') for z in ZONES for g in CONDS],axis=1).reshape(len(d),2,2,len(labels))

def contrast(a):
    # a has zone (core, flank) then condition (control, mutant).
    ratio=np.log2(a[...,1]/a[...,0])
    return ratio[...,0]-ratio[...,1]

def models(mode):
    from sklearn.ensemble import HistGradientBoostingRegressor
    import sklearn
    print('sklearn',sklearn.__version__)
    d=pd.read_parquet(SOURCE)
    views={'monotone':MAIN,'two_densities':MAIN,'with_zone':MAIN+['zone'],
           'chemistry':DNA+['zone'],'chem_ATAC':DNA+['zone','atac'],
           'chem_hist':DNA+['zone']+MORE,'chem_all':DNA+['zone','atac']+MORE}
    y=flatten(d,['gst']).reshape(len(d),2,2)
    ids=(d.chrom.str.removeprefix('chr').astype(int).to_numpy()-1)%5
    keep=(d.direction=='other').to_numpy() if mode=='other' else np.ones(len(d),bool)
    rec=[];estimates={}
    for key,cols in views.items():
        x=flatten(d,cols)
        out=np.full_like(y,np.nan)
        for j in range(5):
            tr=(ids!=j)&keep;te=ids==j
            learner=HistGradientBoostingRegressor(max_iter=100,learning_rate=.08,min_samples_leaf=160,
                                                   max_leaf_nodes=13,l2_regularization=1.,early_stopping=False,
                                                   monotonic_cst=[1,1] if key=='monotone' else None,random_state=941)
            learner.fit(x[tr].reshape(-1,len(cols)),y[tr].ravel())
            out[te]=learner.predict(x[te].reshape(-1,len(cols))).reshape(-1,2,2)
        assert np.isfinite(out).all()
        small=(out<0).sum()
        out=out.clip(min=0)
        estimates[key]=out
        for grp in ['loss','gain','other']:
            for sub,criterion in [('all',np.ones(len(d),bool)),('enhancer',d.wt_active_enh.to_numpy()),
                                  ('distal',(d.tss_dist>2000).to_numpy()&~d.cgi.to_numpy()),('isolated',d.isolated.to_numpy())]:
                use=(d.direction==grp).to_numpy()&criterion
                a=y[use];b=out[use]
                truth=a.mean(0);hat=b.mean(0)
                true_log=contrast(a+.25);model_log=contrast(b+.25)
                rec.append(dict(training=mode,model=key,group=grp,subset=sub,n=sum(use),clipped_overall=small,
                                observed=contrast(truth),predicted=contrast(hat),residual=contrast(truth)-contrast(hat),
                                observed_core=np.log2(truth[0,1]/truth[0,0]),predicted_core=np.log2(hat[0,1]/hat[0,0]),
                                observed_flank=np.log2(truth[1,1]/truth[1,0]),predicted_flank=np.log2(hat[1,1]/hat[1,0]),
                                observed_locus=true_log.mean(),predicted_locus=model_log.mean(),
                                locus_rmse=np.sqrt(np.mean((true_log-model_log)**2)),
                                locus_r2=1-np.sum((true_log-model_log)**2)/np.sum((true_log-true_log.mean())**2),
                                residual_center_mean=(a[:,0,:]-b[:,0,:]).mean(),
                                residual_flank_mean=(a[:,1,:]-b[:,1,:]).mean()))
        print(key,[(q['group'],round(q['observed'],4),round(q['predicted'],4)) for q in rec if q['model']==key and q['subset']=='all'],flush=True)
    pd.DataFrame(rec).to_csv(OUT/f'calibration_{mode}.tsv',sep='\t',index=False,float_format='%.9g')
    np.savez_compressed(RAW/f'calibration_{mode}.npz',row=d.row.to_numpy(),**estimates)

def balance(d,positive,labels,quadratic,baseline=False):
    # Logistic overlap weights. Balance common supported populations, not a causal estimand.
    names=[];arr=[]
    for zone in ZONES:
        for c in labels:
            a=d[zone+'_ctrl_'+c].to_numpy(dtype='f8')
            b=d[zone+'_mut_'+c].to_numpy(dtype='f8')
            if c in ['ncg','nref','nCAC','nCA','nCTC','nCC']:
                names.append(zone+'_'+c);arr.append(a)
            else:
                names.extend([zone+'_'+c+'_mid',zone+'_'+c+'_diff'])
                arr.extend([.5*(a+b),b-a])
        if baseline:
            for c in ['atac','ub','ac','me3']:
                names.append(zone+'_ctrl_'+c);arr.append(np.log1p(d[zone+'_ctrl_'+c].to_numpy(dtype='f8')))
    if quadratic:
        names=names+[n+'_sq' for n in names]
        arr=arr+[x*x for x in arr]
    raw=np.column_stack(arr)
    assert np.isfinite(raw).all()
    scale=raw.std(0)
    assert (scale>0).all()
    x=np.c_[np.ones(len(d)),(raw-raw.mean(0))/scale]
    y=positive.astype('f8')
    def obj(b):
        z=x@b
        loss=np.sum(np.logaddexp(0,z)-y*z)/len(x)
        grad=x.T@(expit(z)-y)/len(x)
        return loss,grad
    sol=minimize(obj,np.zeros(x.shape[1]),jac=True,method='BFGS',options={'gtol':1e-9,'maxiter':1000})
    if not sol.success and np.abs(sol.jac).max()>1e-6:raise RuntimeError(str(sol.message))
    e=expit(x@sol.x)
    w=np.where(positive,1-e,e)
    m=np.column_stack([np.average(raw[positive],weights=w[positive],axis=0),
                       np.average(raw[~positive],weights=w[~positive],axis=0)])
    smd=np.abs(m[:,0]-m[:,1])/scale
    if smd.max()>1e-4:raise ValueError(float(smd.max()))
    desc=pd.DataFrame(dict(covariate=names,diff_before=(raw[positive].mean(0)-raw[~positive].mean(0)),
                           weighting_SD=scale,after_closing=m[:,0],after_other=m[:,1],SMD_after=smd))
    return w,desc

def matched():
    data=pd.read_parquet(SOURCE)
    g=tracks().query("stage=='adult' and mark=='gst' and role=='primary'").reset_index(drop=True)
    q=data[data.direction.isin(['loss','other'])].reset_index(drop=True)
    isloss=q.direction.eq('loss').to_numpy()
    assert isloss.sum()==3782
    raw=np.stack([q[[zone+'_'+t for t in g.track]].to_numpy('f8') for zone in ZONES],axis=1)
    modelspec={'all':([],False,False),'two':(MAIN,False,False),'two_sq':(MAIN,True,False),
               'chemical':(MAIN+['dhCG','dCA','nref','ncg','nCAC','dCC','dCTC'],True,False),
               'plus_baseline':(MAIN+['dhCG','dCA','nref','ncg','nCAC','dCC','dCTC'],True,True),
               'plus_ATAC':(MAIN+['dhCG','dCA','nref','ncg','nCAC','dCC','dCTC','atac'],True,True)}
    rows=[];balance_tables=[];weights=q[['id','row','direction','chrom']].copy()
    libs=[]
    for model,(cols,quad,baseline) in modelspec.items():
        if len(cols):
            w,desc=balance(q,isloss,cols,quad,baseline)
            balance_tables.append(desc.assign(model=model))
        else:w=np.ones(len(isloss))
        weights[model]=w
        rec=dict(model=model,n_loss=sum(isloss),n_other=sum(~isloss))
        ratio={}
        for label,mask in [('loss',isloss),('other',~isloss)]:
            a=w[mask]
            rec['eff_'+label]=a.sum()**2/(a@a)
            rec['max_weight_'+label]=a.max()/a.sum()
            mean=np.average(raw[mask],axis=0,weights=a)
            ratio[label]=np.log2(mean[0]/mean[1])
            for c in ['atac','mCG','CAC','dmCG','dCAC']:
                vals=flatten(q.loc[mask],[c])[:,:,:,0]
                cond=np.average(vals,axis=0,weights=a)
                rec[label+'_'+c+'_core_diff']=cond[0,1]-cond[0,0]
                rec[label+'_'+c+'_flank_diff']=cond[1,1]-cond[1,0]
        for tag,v in [('loss',ratio['loss']),('other',ratio['other']),('difference',ratio['loss']-ratio['other'])]:
            library=g.assign(log2ratio=v,model=model,subset=tag)
            libs.append(library[['model','subset','track','batch','replicate','condition','log2ratio']])
            rows.append(dict(**rec,subset=tag,**fit(library)))
    pd.concat(balance_tables).to_csv(OUT/'calibration_balance.tsv',index=False,sep='\t')
    pd.concat(libs).to_csv(OUT/'calibration_matched_libraries.tsv',index=False,sep='\t')
    weights.to_parquet(OUT/'calibration_weights.parquet',index=False,compression='zstd')
    result=pd.DataFrame(rows)
    result.to_csv(OUT/'calibration_matched.tsv',index=False,sep='\t',float_format='%.9g')
    print(result.query("subset=='difference'")[['model','n_loss','n_other','eff_loss','eff_other','max_weight_loss','max_weight_other','diff_log2ratio','ci95_low','ci95_high']].round(5).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['prep','matched','all','other'])
    args=p.parse_args()
    if args.stage=='prep':prep()
    elif args.stage=='matched':matched()
    else:models(args.stage)
