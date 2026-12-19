# investigations/local_rna/summarize.py
"""Library-level RNA contrasts, detection frequency, local strand geometry and RNA-blind comparison groups."""
from common import R,W,L,read,write
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import t
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression

HERE=Path(__file__).resolve().parent
RES=HERE/'results'
RNA=R/'investigations/rna/tables'
PAIR_NUM=list(range(1,8))
GENOTYPES=['ctrl','mut']


def prepared():
    sites=read(RES/'sites.tsv').merge(read(RES/'context_M25.tsv'),on='site_id',validate='one_to_one')
    c10=read(RES/'context_M10.tsv').add_suffix('_M10').rename(columns={'site_id_M10':'site_id'})
    sites=sites.merge(c10,on='site_id',validate='one_to_one').set_index('site_id')
    sites['core_exonic']=(sites.n_exon_plus+sites.n_exon_minus)>0
    sites['core_stratum']=np.select(
        [sites.core_context.eq('none'),sites.core_context.eq('both'),sites.core_exonic,sites.intronic_no_exon],
        ['none','both','exon','unique_intron'],default='other_gene')
    meta=read(RNA/'public_rnaseq_biology.tsv')
    meta=meta[meta.stage.eq('adult')].set_index('public_name')
    meta['pair']=meta.index.str.extract(r'(\d+)$',expand=False).astype(int)
    assert all(meta.groupby('pair')[x].nunique().eq(1).all() for x in ['sex','age_days','collection_date'])
    sf=read(RNA/'adult_te_size_factors.tsv').set_index('sample').size_factor
    meta['size_factor']=sf
    qa=read(RNA/'public_salmon_qc.tsv').set_index('public_name')
    meta['depth_factor']=qa.loc[meta.index,'processed_pairs']/np.exp(np.log(qa.loc[meta.index,'processed_pairs']).mean())
    bam=pd.DataFrame(json.loads((RES/'bam_inputs.json').read_text())).set_index('sample')
    meta['mapped_factor']=bam.loc[meta.index,'mapped_records']/np.exp(np.log(bam.loc[meta.index,'mapped_records']).mean())
    names=[meta[(meta.pair==i)&meta.condition.eq(g)].index.item() for i in PAIR_NUM for g in GENOTYPES]
    meta=meta.loc[names]
    write(meta.reset_index(),RES/'sample_normalization.tsv')
    q=read(RES/'counts.tsv.gz').set_index(['site_id','sample'])
    q=q.reindex(pd.MultiIndex.from_product([sites.index,names],names=['site_id','sample']))
    assert q.notna().all().all()
    arrays={k:q[k].to_numpy().reshape(len(sites),len(meta)) for k in q}
    with np.load(RES/'profiles.npz') as z:
        assert np.array_equal(z['site_id'],sites.index)
        sample_indices=pd.Index(z['sample']).get_indexer(meta.index)
        assert (sample_indices>=0).all()
        b=z['base'][:,sample_indices,:,:]
        bins=z['bins']
    intervals={'core':(-500,500),'core2kb':(-1000,1000),'left':(-500,0),'right':(0,500),
               'left_flank':(-2000,-500),'right_flank':(500,2000),'left_far':(-5000,-2000),'right_far':(2000,5000)}
    for ss,st in enumerate(['plus','minus']):
        for k,(l,r) in intervals.items():
            mask=(bins[:,0]>=l)&(bins[:,1]<=r)
            arrays[f'{st}_{k}_base']=b[:,:,ss,mask].sum(axis=-1)/(r-l)
    for z in ['','_distinct','_base']:
        arrays[f'total_core{z}']=arrays[f'plus_core{z}']+arrays[f'minus_core{z}']
        arrays[f'total_core2kb{z}']=arrays[f'plus_core2kb{z}']+arrays[f'minus_core2kb{z}']
        for phase in ['flank','far']:
            for st in ['plus','minus']:
                arrays[f'{st}_{phase}{z}']=arrays[f'{st}_left_{phase}{z}']+arrays[f'{st}_right_{phase}{z}']
                if z=='_base': arrays[f'{st}_{phase}{z}']/=2
            arrays[f'total_{phase}{z}']=arrays[f'plus_{phase}{z}']+arrays[f'minus_{phase}{z}']
        arrays[f'out{z}']=arrays[f'minus_left{z}']+arrays[f'plus_right{z}']
        arrays[f'in{z}']=arrays[f'plus_left{z}']+arrays[f'minus_right{z}']
        if z=='_base':
            arrays[f'out{z}']/=2
            arrays[f'in{z}']/=2
        plus=sites.core_context.eq('plus').to_numpy()[:,None]
        minus=sites.core_context.eq('minus').to_numpy()[:,None]
        arrays[f'sense{z}']=np.where(plus,arrays[f'plus_core{z}'],np.where(minus,arrays[f'minus_core{z}'],np.nan))
        arrays[f'antisense{z}']=np.where(plus,arrays[f'minus_core{z}'],np.where(minus,arrays[f'plus_core{z}'],np.nan))
    return sites,meta,arrays,b,bins


def subsets(sites,group):
    d=group.join(sites[['core_context','core_stratum','intronic_no_exon','intergenic_2kb','core_exonic']],how='left')
    assert d.core_context.notna().all()
    return {
      'all':d.index,
      'distal':d.index[d.distal],
      'distal_intergenic_core':d.index[d.distal & d.core_context.eq('none')],
      'distal_intergenic_2kb':d.index[d.distal & d.intergenic_2kb],
      'distal_unique_intron':d.index[d.distal & d.intronic_no_exon],
      'distal_single_strand':d.index[d.distal & d.core_context.isin(['plus','minus'])],
      'distal_no_exon':d.index[d.distal & ~d.core_exonic],
      'distal_visible':d.index[d.distal & d.visible_500.gt(.8)],
      'distal_k4_strict':d.index[d.distal & d.k4_strict],
      'distal_joint':d.index[d.distal & d.joint],
      'distal_k4_not_strict':d.index[d.distal & ~d.k4_strict],
      'proximal':d.index[~d.distal],
      'near_tss':d.index[d.any_tss.le(500)],
    }


def mean_weighted(x,w):
    keep=np.isfinite(x)
    denom=(keep*w[:,None]).sum(axis=0)
    result=np.full(x.shape[1],np.nan)
    np.divide((np.where(keep,x,0)*w[:,None]).sum(axis=0),denom,out=result,where=denom>0)
    return result


def safe_log(x):
    y=np.full_like(x,np.nan,dtype=float)
    np.log2(x,out=y,where=x>0)
    return y


def metrics(arr,idx,scale,w):
    """Equal-site weighted summaries, keeping base quantities linear for shape contrasts."""
    d={k:arr[k][idx,:]/scale for k in arr}
    out={}
    for k in ['total_core','total_core2kb','total_flank','total_far','total_core_distinct',
              'plus_core','minus_core','sense','antisense','out','in']:
        val=mean_weighted(d[k],w)
        out[k]=val
        out[k+'_logmean']=safe_log(val)
        out[k+'_meanlog']=mean_weighted(np.log2(1+d[k]),w)
    for k in ['total_core_base','total_core2kb_base','total_flank_base','total_far_base',
              'plus_core_base','minus_core_base','plus_left_base','plus_right_base',
              'minus_left_base','minus_right_base','sense_base','antisense_base','out_base','in_base']:
        val=mean_weighted(d[k],w)
        out[k]=val
        out[k+'_logmean']=safe_log(val)
    out['focal_log']=safe_log(out['total_core_base']/out['total_flank_base'])
    out['focal_diff']=out['total_core_base']-out['total_flank_base']
    out['outward_log']=safe_log(out['out_base']/out['in_base'])
    out['outward_diff']=out['out_base']-out['in_base']
    out['plus_step_diff']=out['plus_right_base']-out['plus_left_base']
    out['minus_step_diff']=out['minus_left_base']-out['minus_right_base']
    return out


def interval(delta):
    delta=np.asarray(delta,dtype=float)
    q=delta[np.isfinite(delta)]
    if len(q)<2:return (np.nan,np.nan,np.nan,len(q))
    m=q.mean()
    hw=t.ppf(.975,len(q)-1)*q.std(ddof=1)/np.sqrt(len(q))
    return m,m-hw,m+hw,len(q)


def contrast(series):
    ctr=series[::2];mut=series[1::2]
    d=mut-ctr
    mean,lo,hi,n=interval(d)
    return dict(control=np.nanmean(ctr) if np.isfinite(ctr).any() else np.nan,
                mutant=np.nanmean(mut) if np.isfinite(mut).any() else np.nan,effect=mean,lo=lo,hi=hi,
                n_pairs=n,n_positive=int((d>0).sum()))


def report_one(sites,meta,arr,idx,props,weights=None,scale_factor='size_factor'):
    pos=sites.index.get_indexer(idx)
    assert len(pos)>0 and (pos>=0).all()
    weight=np.ones(len(pos)) if weights is None else weights
    output=metrics(arr,pos,meta[scale_factor].to_numpy(),weight)
    info=dict(n_sites=len(idx),n_chr=sites.loc[idx,'chrom'].nunique(),
              ess=weight.sum()**2/(weight@weight),normalization=scale_factor,**props)
    rows=[dict(**info,metric=k,**contrast(v)) for k,v in output.items()]
    libs=[dict(**info,metric=k,sample=sample,value=value) for k,v in output.items() for sample,value in zip(meta.index,v)]
    return rows,libs,output


def get_membership():
    d=pd.read_parquet(R/'investigations/acquisition/results/ring_early_only.parquet')
    d['site_id']='r'+d.row.astype(str)
    assert len(d)==2751
    return d.set_index('site_id')


def raw_summaries(sites,meta,arr):
    groups=get_membership()
    out=[];libs=[]
    for (early,late),d in groups.groupby(['early','late']):
        mapsets={k:subsets(sites,g) for k,g in d.groupby('group')}
        for k in mapsets['R_gain']:
            compare={}
            for g in ('R_gain','R_below'):
                idx=mapsets[g][k]
                if len(idx)<1:continue
                for sc in ['size_factor','depth_factor','mapped_factor']:
                    prop=dict(early=early,late=late,group=g,subset=k)
                    row,lib,series=report_one(sites,meta,arr,idx,prop,scale_factor=sc)
                    out.extend(row);libs.extend(lib)
                    compare[(g,sc)]=series
            for sc in ['size_factor','depth_factor','mapped_factor']:
                if not all((g,sc) in compare for g in ('R_gain','R_below')):continue
                s=compare['R_gain',sc];b=compare['R_below',sc]
                for metric in s:
                    out.append(dict(n_sites=len(mapsets['R_gain'][k]),n_comparator=len(mapsets['R_below'][k]),
                        n_chr=sites.loc[mapsets['R_gain'][k],'chrom'].nunique(),normalization=sc,
                        early=early,late=late,group='gain_minus_below',subset=k,metric=metric,**contrast(s[metric]-b[metric])))
    write(pd.DataFrame(out),RES/'effects.tsv.gz',compression='gzip')
    write(pd.DataFrame(libs),RES/'libraries.tsv.gz',compression='gzip')


def detection(sites,meta,arr):
    norm=meta.size_factor.to_numpy()
    counts=arr['total_core']
    plus=arr['plus_core'];minus=arr['minus_core']
    left_minus=arr['minus_left'];right_plus=arr['plus_right']
    mctrl=counts[:,::2].sum(axis=1)
    mmut=counts[:,1::2].sum(axis=1)
    nn=counts/norm
    site_table=pd.DataFrame(index=sites.index)
    for g,slice_ in [('ctrl',slice(0,None,2)),('mut',slice(1,None,2))]:
        for metric,x in [('total',counts),('plus',plus),('minus',minus),('left_minus',left_minus),
                         ('right_plus',right_plus),('core_distinct',arr['total_core_distinct']),
                         ('antisense',arr['antisense'])]:
            n=x[:,slice_]
            site_table[g+'_'+metric+'_raw']=n.sum(axis=1)
            site_table[g+'_'+metric+'_nlibs']=(n>0).sum(axis=1)
            site_table[g+'_'+metric+'_min']=n.min(axis=1)
            site_table[g+'_'+metric+'_max']=n.max(axis=1)
            site_table[g+'_'+metric+'_mean']=(n/norm[slice_]).mean(axis=1)
        for k in ['total_core_base','total_flank_base','out_base','in_base','plus_left_base','plus_right_base',
                  'minus_left_base','minus_right_base','sense_base','antisense_base']:
            x=arr[k][:,slice_]/norm[slice_]
            site_table[g+'_'+k]=x.mean(axis=1)
    site_table['effect_count']=nn[:,1::2].mean(axis=1)-nn[:,::2].mean(axis=1)
    site_table['effect_log']=np.log2(.5+nn[:,1::2].mean(axis=1))-np.log2(.5+nn[:,::2].mean(axis=1))
    site_table['strict_up']=nn[:,1::2].min(axis=1)>nn[:,::2].max(axis=1)
    site_table['strict_down']=nn[:,1::2].max(axis=1)<nn[:,::2].min(axis=1)
    site_table['paired_up']=((nn[:,1::2]-nn[:,::2])>0).sum(axis=1)
    site_table['effect_focal'] = (site_table.mut_total_core_base-site_table.ctrl_total_core_base) - (site_table.mut_total_flank_base-site_table.ctrl_total_flank_base)
    site_table['effect_outward']=(site_table.mut_out_base-site_table.ctrl_out_base)-(site_table.mut_in_base-site_table.ctrl_in_base)
    site_table['effect_minus_step']=(site_table.mut_minus_left_base-site_table.ctrl_minus_left_base)-(site_table.mut_minus_right_base-site_table.ctrl_minus_right_base)
    site_table['effect_plus_step']=(site_table.mut_plus_right_base-site_table.ctrl_plus_right_base)-(site_table.mut_plus_left_base-site_table.ctrl_plus_left_base)
    stable=lambda name,g:(site_table[g+'_'+name+'_raw']>=5)&(site_table[g+'_'+name+'_nlibs']>=3)
    inc=lambda name: site_table['mut_'+name+'_mean']>site_table['ctrl_'+name+'_mean']
    severe=lambda name:site_table['mut_'+name+'_mean']>=1.5*site_table['ctrl_'+name+'_mean']
    site_table['detected_both_mut']=stable('plus','mut')&stable('minus','mut')
    site_table['outward_both_mut']=stable('left_minus','mut')&stable('right_plus','mut')
    site_table['outward_both_ctrl']=stable('left_minus','ctrl')&stable('right_plus','ctrl')
    site_table['two_outward_increase']=site_table.outward_both_mut&inc('left_minus')&inc('right_plus')&severe('left_minus')&severe('right_plus')
    site_table['two_outward_step_increase']=site_table.two_outward_increase&(site_table.effect_minus_step>0)&(site_table.effect_plus_step>0)
    site_table['candidate_both_focal']=site_table.two_outward_step_increase&(site_table.effect_focal>0)
    site_table['single_focal']= (site_table.effect_focal>0)&((stable('right_plus','mut')&severe('right_plus')&
                                    (site_table.effect_plus_step>0)) | (stable('left_minus','mut')&severe('left_minus')&
                                    (site_table.effect_minus_step>0)))
    site_table['observed_both_any']=(mctrl>0)&(mmut>0)
    site_table['mut_only']=(mctrl==0)&(mmut>0)
    site_table['mut_only_repeated']=(mctrl==0)&stable('total','mut')
    site_table['ctrl_only']=(mctrl>0)&(mmut==0)
    site_table['zero_both']=(mctrl==0)&(mmut==0)
    full=sites.join(site_table)
    write(full.reset_index(),RES/'per_site.tsv.gz',compression='gzip')
    groups=get_membership()
    out=[]
    for (early,late,g),d in groups.groupby(['early','late','group']):
        for key,idx in subsets(sites,d).items():
            if not len(idx):continue
            x=site_table.loc[idx]
            record=dict(early=early,late=late,group=g,subset=key,n_sites=len(x))
            for metric in ['total','plus','minus','antisense','left_minus','right_plus','core_distinct']:
                for cont in GENOTYPES:
                    raw=x[f'{cont}_{metric}_raw'];nlib=x[f'{cont}_{metric}_nlibs']
                    record.update({f'n_{cont}_{metric}_any':int((raw>0).sum()),
                                   f'n_{cont}_{metric}_5in3':int(((raw>=5)&(nlib>=3)).sum()),
                                   f'n_{cont}_{metric}_20in4':int(((raw>=20)&(nlib>=4)).sum()),
                                   f'raw_{cont}_{metric}':raw.sum(min_count=1)})
            for col in ['strict_up','strict_down','detected_both_mut','outward_both_mut','outward_both_ctrl',
                        'two_outward_increase','two_outward_step_increase','candidate_both_focal','single_focal',
                        'observed_both_any','mut_only','mut_only_repeated','ctrl_only','zero_both']:
                record['n_'+col]=int(x[col].sum())
            record['n_positive']=int((x.effect_count>0).sum())
            record['n_focal_positive']=int((x.effect_focal>0).sum())
            record['n_paired_up_all']=int((x.paired_up==7).sum())
            record['median_ctrl_norm']=x.ctrl_total_mean.median()
            record['median_mut_norm']=x.mut_total_mean.median()
            record['median_effect']=x.effect_count.median()
            out.append(record)
    write(pd.DataFrame(out),RES/'detection.tsv')
    return full


def balance(sites,meta,arr):
    """Overlap weights from fixed context or fixed context plus independently observed control RNA."""
    groups=get_membership()
    metrics_use=['total_core','total_core_logmean','total_core_meanlog',
                  'total_core_distinct','total_core_distinct_logmean','total_core_base','total_core_base_logmean',
                  'total_flank_base','focal_log','focal_diff','outward_log','outward_diff',
                  'plus_step_diff','minus_step_diff','antisense','antisense_meanlog']
    summaries=[];folds=[];diagnostics=[];weights=[]
    sf=meta.size_factor.to_numpy()
    for (e,l),group in groups.groupby(['early','late']):
        d=group.join(sites[['core_stratum','core_context','core_exonic','intronic_no_exon','intergenic_2kb']])
        masks={'all':np.ones(len(d),bool),'distal':d.distal,
               'distal_intergenic_core':d.distal & d.core_context.eq('none'),
               'distal_unique_intron':d.distal & d.intronic_no_exon}
        for subset,mask in masks.items():
            x=d.loc[mask].copy()
            idx=sites.index.get_indexer(x.index)
            y=x.group.eq('R_gain').to_numpy()
            if y.sum()<12 or (~y).sum()<12:continue
            fixed=x[['gc','visible_500','e_total_c','a_total_c']].copy()
            for k in ['cpg','any_tss','exon','all_body','repeats','island']:
                fixed['log_'+k]=np.log1p(x[k])
            fixed=pd.concat([fixed,pd.get_dummies(x.core_stratum,prefix='context',dtype=float)],axis=1)
            for design in ['fixed_context','add_control_RNA']:
                pair_summ={}
                for i,pair in enumerate(PAIR_NUM):
                    ctrl=np.arange(0,14,2);ctrl=ctrl[ctrl!=2*i]
                    ft=fixed.copy()
                    if design=='add_control_RNA':
                        for k in ['total_core','total_flank','total_far','plus_core','minus_core']:
                            ft['RNA_'+k]=np.log1p((arr[k][idx,:][:,ctrl]/sf[ctrl]).mean(axis=1))
                    X=StandardScaler().fit_transform(ft)
                    model=LogisticRegression(C=10,max_iter=1000,solver='lbfgs')
                    model.fit(X,y)
                    pr=model.predict_proba(X)[:,1]
                    w=np.where(y,1-pr,pr)
                    if not np.all(np.isfinite(w)):raise ValueError('nonfinite weights')
                    eff=[(w[y].sum()**2/(w[y]@w[y])),(w[~y].sum()**2/(w[~y]@w[~y]))]
                    pair_summ[pair]={}
                    for g,key in [(True,'R_gain'),(False,'R_below')]:
                        z=metrics(arr,idx[y==g],sf,w[y==g])
                        pair_summ[pair][key]={k:np.array(v)[2*i:2*i+2] for k,v in z.items() if k in metrics_use}
                        for k in metrics_use:
                            pair_val=pair_summ[pair][key][k]
                            folds.append(dict(early=e,late=l,subset=subset,design=design,pair=pair,
                                              group=key,metric=k,ctrl=pair_val[0],mut=pair_val[1],
                                              effect=pair_val[1]-pair_val[0]))
                    keys=dict(early=e,late=l,subset=subset,design=design,pair=pair,
                              n_gain=int(y.sum()),n_below=int((~y).sum()),ess_gain=eff[0],ess_below=eff[1])
                    for v,col in enumerate(ft.columns):
                        a=np.average(X[y,v],weights=w[y]);b=np.average(X[~y,v],weights=w[~y])
                        diagnostics.append(dict(**keys,metric='train_'+col,standardized_pre=X[y,v].mean()-X[~y,v].mean(),
                                                standardized_weighted=a-b))
                    held=arr['total_core'][idx,2*i]/sf[2*i]
                    diagnostics.append(dict(**keys,metric='held_ctrl_core_count',
                         standardized_pre=held[y].mean()-held[~y].mean(),
                         standardized_weighted=np.average(held[y],weights=w[y])-np.average(held[~y],weights=w[~y])))
                    for s,v in zip(x.index,w):
                        weights.append(dict(**{k:keys[k] for k in ['early','late','subset','design','pair']},site_id=s,weight=v))
                for metric in metrics_use:
                    v=np.concatenate([pair_summ[p]['R_gain'][metric] for p in PAIR_NUM])
                    u=np.concatenate([pair_summ[p]['R_below'][metric] for p in PAIR_NUM])
                    shared=dict(early=e,late=l,subset=subset,design=design,n_gain=int(y.sum()),n_below=int((~y).sum()),metric=metric)
                    for key,ser in [('R_gain',v),('R_below',u),('gain_minus_below',v-u)]:
                        summaries.append(dict(**shared,group=key,**contrast(ser)))
    write(pd.DataFrame(summaries),RES/'balanced_effects.tsv.gz',compression='gzip')
    write(pd.DataFrame(folds),RES/'balanced_pairs.tsv.gz',compression='gzip')
    write(pd.DataFrame(diagnostics),RES/'balance_diagnostics.tsv.gz',compression='gzip')
    write(pd.DataFrame(weights),RES/'balance_weights.tsv.gz',compression='gzip')


def positive_controls(sites,meta,arr):
    sel=sites.group.eq('TSS_control').to_numpy()
    b=sites[sel]
    strand=b.known_strand.to_numpy()[:,None]
    oriented={}
    for k in ['left','right','left_flank','right_flank']:
        flip={'left':'right','right':'left','left_flank':'right_flank','right_flank':'left_flank'}[k]
        oriented[k+'_sense']=np.where(strand=='+',arr['plus_'+k+'_base'][sel],arr['minus_'+flip+'_base'][sel])
        oriented[k+'_opposite']=np.where(strand=='+',arr['minus_'+k+'_base'][sel],arr['plus_'+flip+'_base'][sel])
    cols={k:v/meta.size_factor.to_numpy() for k,v in oriented.items()}
    out=[]
    data=[]
    for group,ids in b.groupby('abundance').indices.items():
        raise_if=np.array(list(ids),int)
        for k,v in cols.items():
            for sam,obs in zip(meta.index,v[raise_if].mean(axis=0)):
                out.append(dict(abundance=group,region=k,sample=sam,base_per_bp=obs,n_sites=len(raise_if)))
        sense_down=cols['right_sense'][raise_if]
        sense_up=cols['left_sense'][raise_if]
        anti_up=cols['left_opposite'][raise_if]
        for i in range(len(raise_if)):
            data.append(dict(site_id=b.index[raise_if[i]],abundance=group,
                ctrl_sense_down=sense_down[i,::2].mean(),ctrl_sense_up=sense_up[i,::2].mean(),
                ctrl_anti_up=anti_up[i,::2].mean()))
    write(pd.DataFrame(out),RES/'tss_controls.tsv')
    write(pd.DataFrame(data),RES/'tss_control_sites.tsv')


if __name__=='__main__':
    sites,meta,arr,b,bins=prepared()
    raw_summaries(sites,meta,arr)
    detection(sites,meta,arr)
    balance(sites,meta,arr)
    positive_controls(sites,meta,arr)
    print('completed',len(sites),'sites',len(meta),'libraries')
