# investigations/noncg/code/heldout.py
"""Chromosome holdouts to compare information in CG, non-CG and chromatin.

These regressions describe conditional associations among separate assays.
Model scores do not identify causal pathways. Uncertainty from dropping a
chromosome describes genomic sensitivity within the same laboratory samples.
"""
from pathlib import Path
import os,sys,argparse
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.linalg import lstsq
from panel_features import HIST,MORE,CXS,get_frame,OUT
from pilot_regions import LABELS
from pilot_quantify import METHODS,SIDS

BASE=Path(os.environ['RAW'])/'predictions'
COVS=['chr','start','end','width','row','feature','group','signal_ok','core_cre','Fold','FDR','nref','ncg','GCpct','n_N','cg_coverage',
      'overlap_GST401','overlap_GST401_up','overlap_GST401_down','overlap_GSTbroad','overlap_gene','fold5','nref_200',
      'cg_mc_log2fc','residual','pc1_ctrl','pc1_diff']
GST=['adult_gst_log','adult_gst_diff','adult_gst_250724_log','adult_gst_250917_log','adult_gst_260404_log','P12_gst_log','P13_gst_log']
CG=['adult_mCG_diff','adult_hCG_diff','adult_mCG_mid','adult_hCG_mid']
H=['adult_'+x+'_log' for x in HIST]
HM=['adult_'+x+'_mid' for x in HIST]
HEX=['adult_'+x+u for x in MORE for u in ['_log','_mid']]
XTRA=['P12_'+x+u for x in ['ub','ac','me3'] for u in ['_log','_mid']]
CHEM=set(['CA','CAC','CAother','CC','CTC','CH','CY']+LABELS)

def columns():
    fields=list(COVS+GST+CG+H+HM+HEX+XTRA)
    fields += ['n_'+x for x in sorted(CHEM)]
    for method in METHODS:
        for ctx in sorted(CHEM):
            fields += [f'{method}_{ctx}_{k}' for k in ['min','mean_n','diff','mid','pooldiff']]
            if ctx in ['CA','CAC','CAother','CC','CTC','CH']:
                fields += [f'{method}_{ctx}_{sid}' for sid in SIDS]
    return fields

def build(mark):
    a=get_frame(mark,columns())
    a['chrom']=a.chr.str.removeprefix('chr').astype(int)
    a['target']=a.Fold if mark in ['GST401','GSTbroad'] else a.adult_gst_log
    a['cg_perkb']=a.nref*1000/a.width
    a['cg_ref_present']=(a.nref>0).astype(int)
    a['logwidth']=np.log(a.width)
    a['gene_overlaps']=np.log1p(a.overlap_gene)
    a['GC2']=(a.GCpct-40)**2
    a['cg_observed']=a.cg_coverage.fillna(0)
    a['cg_saturation']=np.log1p(a.cg_perkb)
    a['adult_modCG_diff']=a.adult_mCG_diff+a.adult_hCG_diff
    for c in CG+['adult_modCG_diff']:
        # No reference CG -> 0 modified CG sites per kb by definition, regardless of rate.
        a[c+'_perkb']=(a[c]*a.cg_perkb/100).mask(a.nref==0,0)
    for c in LABELS:
        a['perkb_'+c]=a['n_'+c]*1000/a.width
    for method in METHODS:
        for ctx in ['CA','CAC','CTC','CC','CAother','CH']:
            k=method+'_'+ctx
            a[k+'_diff_perkb']=a[k+'_diff']*a['n_'+ctx]*10/a.width
            a[k+'_mid_perkb']=a[k+'_mid']*a['n_'+ctx]*10/a.width
            a[k+'_control']=.5*(a[k+'_ctrl_3200']-a[k+'_ctrl_3139']+a[k+'_mut_3391']-a[k+'_mut_3201'])
            a[k+'_control2']=.5*(a[k+'_ctrl_3200']-a[k+'_ctrl_3139']-a[k+'_mut_3391']+a[k+'_mut_3201'])
            a[k+'_assayed']=a[k+'_mean_n']/a['n_'+ctx].replace(0,np.nan)
    return a

SEQ=['GCpct','GC2','cg_perkb','cg_saturation','cg_observed','gene_overlaps','logwidth','cg_ref_present']+['perkb_'+x for x in LABELS if x!='CTT']
CLEVEL=[x+'_perkb' for x in CG]
CDIFF=[x+'_perkb' for x in CG[:2]]
CADD=[x+'_perkb' for x in CG[2:]]
def models(method,kind):
    ca=method+'_CA'
    cac=method+'_CAC'
    ch=method+'_CH'
    cc=method+'_CC'
    ctc=method+'_CTC'
    seq=SEQ+[ca+'_assayed',cc+'_assayed']
    rich=seq+CLEVEL+H+HM
    ng=[ca+'_diff',ca+'_mid',ca+'_diff_perkb',ca+'_mid_perkb']
    if kind=='primary':
        spec=dict(seq=seq,mc_only=['adult_mCG_diff_perkb'],CG=CDIFF,Ub=['adult_ub_log'],Hist=H,
                  CA=[ca+'_diff'],CAC=[cac+'_diff'],CTC=[ctc+'_diff'],CC=[cc+'_diff'],
                  ChromCG=H+CDIFF,ChromCG_CA=H+CDIFF+[ca+'_diff'],ChromCG_CAC=H+CDIFF+[cac+'_diff'],
                  ChromCG_CA_CAC=H+CDIFF+[ca+'_diff',cac+'_diff'],
                  rich=rich,rich_CA=rich+ng,rich_CAC=rich+[cac+'_diff',cac+'_mid',cac+'_diff_perkb',cac+'_mid_perkb'],
                  rich_CA_CAC=rich+ng+[cac+'_diff',cac+'_mid',cac+'_diff_perkb',cac+'_mid_perkb'],
                  rich_CTC=rich+[ctc+'_diff',ctc+'_mid',ctc+'_diff_perkb',ctc+'_mid_perkb'],
                  rich_CC=rich+[cc+'_diff',cc+'_mid',cc+'_diff_perkb',cc+'_mid_perkb'],
                  rich_CA_null1=rich+[ca+'_control'],rich_CA_null2=rich+[ca+'_control2'],
                  rich_CA_noUb=[x for x in rich if not x.startswith('adult_ub_')]+ng,
                  rich_noUb=[x for x in rich if not x.startswith('adult_ub_')],
                  rich_noCG=seq+H+HM,rich_CA_noCG=seq+H+HM+ng,
                  extended=rich+HEX+XTRA,extended_CA=rich+HEX+XTRA+ng,
                  extended_CA_CAC=rich+HEX+XTRA+ng+[cac+'_diff',cac+'_mid',cac+'_diff_perkb',cac+'_mid_perkb'])
    elif kind=='coverage':
        spec=dict(seq=seq,mc_only=['adult_mCG_diff_perkb'],CG=CDIFF,Ub=['adult_ub_log'],Hist=H,CA=[ca+'_diff'],
                  ChromCG=H+CDIFF,ChromCG_CA=H+CDIFF+[ca+'_diff'],rich=rich,rich_CA=rich+ng,
                  rich_CA_null1=rich+[ca+'_control'],rich_CA_null2=rich+[ca+'_control2'],
                  extended=rich+HEX+XTRA,extended_CA=rich+HEX+XTRA+ng)
    elif kind=='reverse':
        spec=dict(CG=CDIFF,mc_only=['adult_mCG_diff_perkb'],totalCG=['adult_modCG_diff_perkb'],GST=['adult_gst_log'],Ub=['adult_ub_log'],
                  Hist=H,rich=rich,rich_GST=rich+['adult_gst_log'],extended=rich+HEX+XTRA,
                  extended_GST=rich+HEX+XTRA+['adult_gst_log'])
    elif kind=='motifs':
        spec=dict(rich=rich)
        for ctx in LABELS+['CA','CH','CY','CAother']:
            spec['rich_'+ctx]=rich+[method+'_'+ctx+'_diff']
        spec['rich_all']=rich+[method+'_'+ctx+'_diff' for ctx in LABELS]
        spec['rich_exceptCAC']=rich+[method+'_'+ctx+'_diff' for ctx in LABELS if ctx!='CAC']
    else: raise ValueError(kind)
    return spec

def contrasts(kind):
    if kind=='reverse':return [('rich','rich_GST'),('extended','extended_GST'),('mc_only','totalCG')]
    if kind=='motifs':return [('rich','rich_'+x) for x in LABELS+['CA','CH','CY','CAother','all']]+[('rich_exceptCAC','rich_all')]
    simple=[('Hist','ChromCG'),('ChromCG','ChromCG_CA'),('rich','rich_CA'),('rich','rich_CA_null1'),('rich','rich_CA_null2'),('extended','extended_CA')]
    if kind=='coverage':return simple
    return simple+[('ChromCG','ChromCG_CAC'),('rich','rich_CAC'),('rich','rich_CTC'),('rich','rich_CC'),('rich_CA','rich_CA_CAC'),
                   ('rich_CAC','rich_CA_CAC'),('rich_CA_noUb','rich_CA'),('rich_noUb','rich'),('rich_noCG','rich'),('rich_CA_noCG','rich_CA'),
                   ('extended_CA','extended_CA_CAC')]

def eligibility(t,mark,method,kind):
    use=t.signal_ok & np.isfinite(t.target)
    if mark=='tile':
        use &= (t.width==10000)&(t.ncg>=10)&(t.cg_coverage>=.7)
        if method=='emseq':
            use &= (t.emseq_CA_min>=50)&(t.emseq_CAC_min>=25)&(t.emseq_CC_min>=25)
        else:
            use &= (t.wgbs_CA_min>=10)&(t.wgbs_CAC_min>=5)&(t.wgbs_CC_min>=5)
    else:
        use &= ((t.nref==0)|(t.ncg>0))&(t[method+'_CA_min']>=1)
    return use

def crossfit_ols(t,features,ycol,within_bp=None):
    """OLS via per-fold sufficient statistics. Drop near-collinear dimensions explicitly."""
    names=sorted({x for xset in features.values() for x in xset})
    y=t[ycol].to_numpy('f8')
    a=t[names].to_numpy('f8')
    folds=t.fold5.to_numpy()
    assert np.isfinite(a).all() and np.isfinite(y).all()
    if within_bp:
        keys=t.chrom.to_numpy()*10**6 + (t.start.to_numpy()//within_bp)
        _,group,counts=np.unique(keys,return_inverse=True,return_counts=True)
        assert min(counts)>=2
        y-=np.bincount(group,weights=y)[group]/counts[group]
        for j in range(a.shape[1]):a[:,j]-=np.bincount(group,weights=a[:,j])[group]/counts[group]
    pred={k:np.full(len(t),np.nan) for k in features}
    for k in range(5):
        test=folds==k
        tr=a[~test]
        mu=tr.mean(0)
        sd=tr.std(0)
        sd[sd<1e-10]=1
        tr=(tr-mu)/sd
        ve=(a[test]-mu)/sd
        my=y[~test].mean()
        g=tr.T@tr
        h=tr.T@(y[~test]-my)
        for key,cols in features.items():
            idx=[names.index(x) for x in cols]
            sub=g[np.ix_(idx,idx)]
            b,_,_,_=lstsq(sub,h[idx],cond=1e-10,lapack_driver='gelsy')
            pred[key][test]=my+ve[:,idx]@b
    for q in pred.values():assert np.isfinite(q).all()
    return y,pred

def stats(y,pred,t,pairs,metadata,ranks=False):
    ch=t.chrom.to_numpy(dtype=int)
    sy=np.bincount(ch,weights=y,minlength=20)[1:]
    ss=np.bincount(ch,weights=y**2,minlength=20)[1:]
    size=np.bincount(ch,minlength=20)[1:]
    present=size>0
    assert present.sum()>=2
    denom=np.sum((y-y.mean())**2)
    jack_var=ss.sum()-ss-(sy.sum()-sy)**2/(len(y)-size)
    result=[];errors={};gains=[]
    for k,p in pred.items():
        e=np.bincount(ch,weights=(p-y)**2,minlength=20)[1:]
        errors[k]=e
        result.append(dict(**metadata,model=k,n=len(y),R2=1-e.sum()/denom,rmse=np.sqrt(e.sum()/len(y)),
                           pearson=np.corrcoef(y,p)[0,1],rho=(spearmanr(y,p).statistic if ranks else np.nan)))
    for small,big in pairs:
        e=errors[small]-errors[big]
        d=e.sum()/denom
        j=((e.sum()-e)/jack_var)[present]
        se=np.sqrt((len(j)-1)*np.var(j))
        gains.append(dict(**metadata,smaller=small,larger=big,n=len(y),R2_gain=d,
                          relative_mse_gain=e.sum()/errors[small].sum(),n_chr_win=(e>0).sum(),
                          min_leave_chr=float(j.min()),max_leave_chr=float(j.max()),jack_se=se,
                          jack_low=d-1.96*se,jack_high=d+1.96*se))
    return result,gains

def fit(df,mark,method,kind,pop,ycol,within=None):
    spec=models(method,kind)
    names=sorted({var for cols in spec.values() for var in cols})
    ok=eligibility(df,mark,method,kind)&df[names+[ycol]].notna().all(axis=1)
    if pop=='no_diff_GST':ok&=(df.overlap_GST401_up+df.overlap_GST401_down==0)
    if pop=='no_GST':ok&=(df.overlap_GST401==0)&(df.overlap_GSTbroad==0)
    if pop=='genic':ok&=(df.overlap_gene>0)
    if pop=='outside':ok&=(df.overlap_gene==0)
    if pop=='midGC':ok&=df.GCpct.between(35,45)
    if pop=='highCG':ok&=(df.nref>100)
    if pop=='lowCG':ok&=(df.nref<50)
    if pop=='EMbalanced':ok&=(df.emseq_CA_min>=200)&(df.emseq_CAC_min>=50)
    if pop=='no_Ub_change':ok&=df.adult_ub_log.abs().lt(.1)
    if pop=='detectable':ok&=df.adult_gst_log.abs().gt(.1)
    if within:
        g=df.loc[ok,'chrom']*10**6+df.loc[ok,'start']//within
        ok.loc[ok]=g.map(g.value_counts())>=2
    take=list(dict.fromkeys(names+[ycol,'row','chrom','start','fold5']))
    sub=df.loc[ok,take].copy()
    idx=sub.index.to_numpy()
    y,pred=crossfit_ols(sub,spec,ycol,within)
    meta=dict(feature=mark,outcome=ycol,method=method,kind=kind,population=pop,within_bp=within or 0)
    rows,gains=stats(y,pred,sub,contrasts(kind),meta,ranks=(pop=='all' and not within and ycol=='target'))
    if pop=='all' and not within and kind in ('primary','coverage') and ycol=='target':
        pp=df.loc[idx,['chr','start','end','row','target','fold5']].copy()
        for col,p in pred.items(): pp[col]=p.astype('float32')
        pp.to_parquet(BASE/f'{mark}_{method}_{kind}.parquet',compression='zstd',index=False)
    return rows,gains

def main(mark):
    BASE.mkdir(exist_ok=True)
    df=build(mark)
    result=[];gain=[]
    for method in METHODS:
        plan=[('coverage','all','target',None),('primary','all','target',None)]
        if mark=='tile':
            plan+=[('primary',pop,'target',None) for pop in ['no_diff_GST','no_GST','genic','outside','midGC','lowCG','highCG','no_Ub_change']]
            if method=='emseq':plan.append(('primary','EMbalanced','target',None))
            plan+=[('primary','all',col,None) for col in GST[1:]]
            plan+=[('primary','all','target',bp) for bp in [100000,1000000]]
            plan.append(('motifs','all','target',None))
            for ctx in ['CA','CAC','CTC','CC']:
                plan+=[('reverse',pop,method+'_'+ctx+'_diff',None) for pop in ['all','no_GST']]
        if mark in ['GST401','GSTbroad']:
            plan+=[('coverage','all',col,None) for col in GST[:5]]
        for kind,pop,ycol,within in plan:
            r,g=fit(df,mark,method,kind,pop,ycol,within)
            result+=r;gain+=g
            print(mark,method,kind,pop,ycol,within,r[0]['n'],
                  {x['model']:round(x['R2'],3) for x in r if x['model'] in ['CG','Hist','Ub','CA','CAC','rich','rich_CA','rich_GST','rich_CA_CAC']},flush=True)
    for tab,id in [(result,'model'),(gain,'gain')]:
        pd.DataFrame(tab).to_csv(OUT/f'heldout_{id}_{mark}.tsv',sep='\t',index=False,na_rep='NA',float_format='%.9g')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mark',choices=['tile','GST401','GSTbroad','K119ub','gene'])
    args=p.parse_args()
    main(args.mark)
