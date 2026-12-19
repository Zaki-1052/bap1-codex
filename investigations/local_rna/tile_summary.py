# investigations/local_rna/tile_summary.py
"""Evaluate local nuclear RNA at the full developmental DNA tail window panel."""
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
import bioframe as bf
from scipy.stats import t
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from common import R,W,read,write
from summarize import safe_log,mean_weighted,contrast

HERE=Path(__file__).resolve().parent
RES=HERE/'results'
STORE=W/'retained/local_rna/tiles'
PANEL=R/'investigations/acquisition/results/windows.parquet'
GENES=W/'retained/acquisition/gene.parquet'
FLAGS=['both','k4_alone','ring_alone','neither']
FOLDS=['11','22','12','21']
TRAIN=np.array([0,1,2,3,6,7,10,11]) # pairs 1,2,4,6
TEST=np.array([4,5,8,9,12,13]) # pairs 3,5,7


def annotate(x):
    g=pd.read_parquet(GENES)
    assert g.gene_id.is_unique and g.strand.isin(['+','-']).all()
    overlap=bf.overlap(x[['chrom','start','end']],g[['chrom','start','end','strand','gene_id','name']],
                       how='inner',return_index=True)
    assert overlap['index'].notna().all()
    c=overlap.groupby(['index','strand_']).gene_id_.nunique().unstack(fill_value=0).reindex(x.index,fill_value=0)
    c.columns=['n_gene_plus' if z=='+' else 'n_gene_minus' for z in c.columns]
    assert len(c.columns)==2
    x=x.join(c)
    total=x.n_gene_plus+x.n_gene_minus
    # Parent annotation uses the same M25 gene set and half-open distances.
    assert (total.gt(0)==x.all_body.le(250)).mean()>.999 # boundary equality can differ by one base
    unique=overlap[overlap['index'].isin(x.index[total==1])].set_index('index')
    assert unique.index.is_unique
    x['host_id']=unique.gene_id_
    x['host_name']=unique.name_
    x['host_strand']=unique.strand_
    x['context']=np.select([total.eq(0),total.gt(1),x.exon.le(250)],
                              ['intergenic','multiple_genes','exon'],default='unique_intron')
    x['neighborhood']=x.chrom+':'+(x.start//25000).astype(str)
    x['gene_or_bin']=x.host_id.fillna(x.neighborhood)
    write(x[['chrom','start','end','n_gene_plus','n_gene_minus','host_id','host_name','host_strand',
             'context','neighborhood','gene_or_bin']].reset_index(names='id'),RES/'tile_context.tsv.gz',compression='gzip')
    return x


def load():
    x=annotate(pd.read_parquet(PANEL))
    meta=read(RES/'sample_normalization.tsv').set_index('public_name')
    assert meta.condition.tolist()==['ctrl','mut']*7
    qc=read(RES/'tile_bam_qc.tsv').set_index('sample')
    f=qc.loc[meta.index,'genomic_fragments'].astype(float)
    meta['unique_factor']=f/np.exp(np.log(f).mean())
    write(meta.reset_index(),RES/'tile_normalization.tsv')
    n=[];j=[];b=[]
    for sample in meta.index:
        with np.load(STORE/(sample+'.npz')) as z:
            assert z['n'].shape==(len(x),2)
            n.append(z['n']);j.append(z['j']);b.append(z['b'])
    n=np.stack(n,axis=1);j=np.stack(j,axis=1);b=np.stack(b,axis=1)
    out={}
    for st,i in [('plus',0),('minus',1)]:
        out[st+'_frag']=n[:,:,i]
        out[st+'_junction']=j[:,:,i]
        for key,l,r in [('core500',7,9),('core1000',6,10),('left500',6,8),('right500',8,10),
                        ('left250',7,8),('right250',8,9),('leftflank',0,6),('rightflank',10,16)]:
            out[st+'_'+key]=b[:,:,i,l:r].sum(axis=-1,dtype=np.int32).astype(np.float32)/((r-l)*250)
        out[st+'_flank']=(out[st+'_leftflank']+out[st+'_rightflank'])/2
    for key in ['frag','junction','core500','core1000','flank','left500','right500','left250','right250']:
        out[key]=out['plus_'+key]+out['minus_'+key]
    out['outward']=(out['minus_left500']+out['plus_right500'])/2
    out['inward']=(out['plus_left500']+out['minus_right500'])/2
    out['outward250']=(out['minus_left250']+out['plus_right250'])/2
    out['inward250']=(out['plus_left250']+out['minus_right250'])/2
    plus=x.host_strand.eq('+').to_numpy()[:,None]
    minus=x.host_strand.eq('-').to_numpy()[:,None]
    for k in ['frag','core500','core1000','flank','junction']:
        out['host_'+k]=np.where(plus,out['plus_'+k],np.where(minus,out['minus_'+k],np.nan))
        out['anti_'+k]=np.where(plus,out['minus_'+k],np.where(minus,out['plus_'+k],np.nan))
    return x,meta,out,b,n,j


def subsets(x):
    main=np.ones(len(x),bool)
    return {'all':main,
      'outside_ring_tested':~x.ring_tested,
      'distal':x.distal,
      'distal_outside_ring':x.distal&~x.ring_tested,
      'distal_intergenic':x.distal&x.context.eq('intergenic'),
      'distal_intergenic_2kb':x.distal&x.all_body.gt(2000),
      'distal_outside_ring_intergenic_2kb':x.distal&~x.ring_tested&x.all_body.gt(2000),
      'distal_unique_intron':x.distal&x.context.eq('unique_intron'),
      'distal_outside_ring_unique_intron':x.distal&~x.ring_tested&x.context.eq('unique_intron'),
      'distal_nonrepeat_visible':x.distal&x.repeats.gt(250)&x.visible.gt(400),
      'near_known_start':x.any_tss.le(500),
      'not_distal':~x.distal}


def weights(x,idx,key):
    n=len(idx)
    if key=='tile':return np.ones(n)
    v=x.iloc[idx][key]
    counts=v.value_counts()
    w=1/v.map(counts).to_numpy()
    assert np.isclose(w.sum(),len(counts))
    return w


def summarize(arr,idx,sf,w):
    d={}
    for key in ['frag','junction','core500','core1000','flank',
                'plus_frag','minus_frag','outward','inward','outward250','inward250',
                'host_frag','anti_frag','host_core500','anti_core500','host_core1000','anti_core1000',
                'host_flank','anti_flank','plus_left500','plus_right500','minus_left500','minus_right500']:
        a=arr[key][idx,:]/sf
        d[key]=mean_weighted(a,w)
        d[key+'_logmean']=safe_log(d[key])
        if key in ['frag','junction','host_frag','anti_frag']:
            d[key+'_meanlog']=mean_weighted(np.log2(1+a),w)
    d['focal_log']=safe_log(d['core1000']/d['flank'])
    d['focal500_log']=safe_log(d['core500']/d['flank'])
    d['focal_diff']=d['core1000']-d['flank']
    d['outward_log']=safe_log(d['outward']/d['inward'])
    d['outward250_log']=safe_log(d['outward250']/d['inward250'])
    d['outward_diff']=d['outward']-d['inward']
    d['plus_step']=d['plus_right500']-d['plus_left500']
    d['minus_step']=d['minus_left500']-d['minus_right500']
    d['anti_focal_log']=safe_log(d['anti_core1000']/d['anti_flank'])
    return d


def compact_metrics():
    return ['frag','frag_logmean','frag_meanlog','junction','junction_logmean','core500','core500_logmean',
       'core1000','core1000_logmean','flank','flank_logmean','focal_log','focal500_log','focal_diff',
       'outward_log','outward250_log','outward_diff','plus_step','minus_step',
       'host_frag','host_frag_logmean','host_frag_meanlog','anti_frag','anti_frag_logmean','anti_frag_meanlog',
       'anti_core1000_logmean','anti_focal_log']


def raw(x,meta,arr):
    out=[];libs=[]
    s=subsets(x)
    for split in FOLDS:
        for kind in ['gain','loss']:
            state=x[kind+split]
            flags={k:x['flag_'+k] for k in FLAGS}
            flags['all']=np.ones(len(x),bool)
            flags['ac_loss']=x.flag_ac_loss
            flags['no_ac_loss']=~x.flag_ac_loss
            for label,mask in s.items():
                for unit in ['tile','neighborhood','gene_or_bin']:
                    for scaling in ['size_factor','depth_factor','unique_factor']:
                        if (unit!='tile' or scaling!='size_factor') and (split not in ['11','22'] or label not in ['distal','distal_outside_ring','distal_intergenic_2kb','distal_unique_intron']):continue
                        sf=meta[scaling].to_numpy()
                        data={};info={}
                        for flag,keep in flags.items():
                            idx=np.flatnonzero(mask&state&keep)
                            if len(idx)==0:continue
                            w=weights(x,idx,unit)
                            y=summarize(arr,idx,sf,w)
                            data[flag]=y
                            keys=dict(split=split,direction=kind,subset=label,flag=flag,unit=unit,normalization=scaling,
                                n=len(idx),n_neighborhood=x.neighborhood.iloc[idx].nunique(),n_genes=x.host_id.iloc[idx].nunique(),
                                effective_tiles=w.sum()**2/(w@w))
                            info[flag]=keys
                            for metric in compact_metrics():
                                val=y[metric]
                                out.append(dict(**keys,metric=metric,**contrast(val)))
                                if scaling=='size_factor' and unit=='tile':
                                    for sample,v in zip(meta.index,val):
                                        libs.append(dict(**keys,metric=metric,sample=sample,value=v))
                        for test,ref in [('both','neither'),('both','k4_alone'),('both','ring_alone'),
                                         ('k4_alone','neither'),('ring_alone','neither'),('ac_loss','no_ac_loss')]:
                            if test not in data or ref not in data:continue
                            keys=info[test].copy()
                            keys['flag']=test+'_minus_'+ref
                            keys['n_ref']=info[ref]['n']
                            for metric in compact_metrics():
                                out.append(dict(**keys,metric=metric,**contrast(data[test][metric]-data[ref][metric])))
    write(pd.DataFrame(out),RES/'tile_effects.tsv.gz',compression='gzip')
    write(pd.DataFrame(libs),RES/'tile_libraries.tsv.gz',compression='gzip')


def per_window(x,meta,arr,b):
    sf=meta.size_factor.to_numpy()
    d=pd.DataFrame(index=x.index)
    for kind,sl in [('ctrl',slice(0,None,2)),('mut',slice(1,None,2))]:
        for key in ['frag','plus_frag','minus_frag','anti_frag','host_frag','junction']:
            v=arr[key][:,sl]
            d[kind+'_'+key+'_raw']=np.sum(v,axis=1)
            d[kind+'_'+key+'_nlib']=np.sum(v>0,axis=1)
            d[kind+'_'+key+'_norm']=np.mean(v/sf[sl],axis=1)
        for key in ['core500','core1000','flank','outward','inward','plus_left500','plus_right500','minus_left500','minus_right500',
                    'plus_left250','plus_right250','minus_left250','minus_right250']:
            d[kind+'_'+key]=np.mean(arr[key][:,sl]/sf[sl],axis=1)
    d['effect_frag']=d.mut_frag_norm-d.ctrl_frag_norm
    d['logeffect_frag']=np.log2(.5+d.mut_frag_norm)-np.log2(.5+d.ctrl_frag_norm)
    d['effect_focal']=(d.mut_core1000-d.ctrl_core1000)-(d.mut_flank-d.ctrl_flank)
    d['effect_outward']=(d.mut_outward-d.ctrl_outward)-(d.mut_inward-d.ctrl_inward)
    d['effect_plus_step']=(d.mut_plus_right500-d.ctrl_plus_right500)-(d.mut_plus_left500-d.ctrl_plus_left500)
    d['effect_minus_step']=(d.mut_minus_left500-d.ctrl_minus_left500)-(d.mut_minus_right500-d.ctrl_minus_right500)
    v=arr['frag']/sf
    d['strict_up']=v[:,1::2].min(axis=1)>v[:,::2].max(axis=1)
    d['strict_down']=v[:,1::2].max(axis=1)<v[:,::2].min(axis=1)
    d['n_pair_up']=((v[:,1::2]-v[:,::2])>0).sum(axis=1)
    d['mut_only']=(d.ctrl_frag_raw==0)&(d.mut_frag_raw>0)
    d['zero_both']=(d.ctrl_frag_raw==0)&(d.mut_frag_raw==0)
    d['mut_repeat_only']=d.mut_only&d.mut_frag_raw.ge(5)&d.mut_frag_nlib.ge(3)
    d['ctrl_repeat_only']=(d.mut_frag_raw==0)&d.ctrl_frag_raw.ge(5)&d.ctrl_frag_nlib.ge(3)
    d['single_direction']=((d.mut_plus_frag_raw>=5)&(d.mut_plus_frag_nlib>=3)&
         (d.mut_plus_frag_norm>=1.5*d.ctrl_plus_frag_norm)&(d.effect_plus_step>0) |
         ((d.mut_minus_frag_raw>=5)&(d.mut_minus_frag_nlib>=3)&
         (d.mut_minus_frag_norm>=1.5*d.ctrl_minus_frag_norm)&(d.effect_minus_step>0))) & d.effect_focal.gt(0)
    d['both_directions']=((d.mut_plus_frag_raw>=5)&(d.mut_plus_frag_nlib>=3)&
        (d.mut_minus_frag_raw>=5)&(d.mut_minus_frag_nlib>=3)&
        (d.mut_plus_frag_norm>=1.5*d.ctrl_plus_frag_norm)&(d.mut_minus_frag_norm>=1.5*d.ctrl_minus_frag_norm)&
        (d.mut_plus_right250>=1.5*d.ctrl_plus_right250)&(d.mut_minus_left250>=1.5*d.ctrl_minus_left250)&
        ((arr['plus_right250'][:,1::2]>0).sum(axis=1)>=3)&((arr['minus_left250'][:,1::2]>0).sum(axis=1)>=3)&(d.effect_plus_step>0)&(d.effect_minus_step>0)&d.effect_focal.gt(0))
    # Candidate screens with disjoint adult discovery and verification pairs.
    def screen(vec,core,flank,select,min_reads,min_lib,fold):
        ctrl=select[::2];mut=select[1::2]
        v=vec/sf
        a=v[:,ctrl].mean(axis=1);z=v[:,mut].mean(axis=1)
        c=core/sf;f=flank/sf
        local=(c[:,mut].mean(axis=1)-c[:,ctrl].mean(axis=1))-(f[:,mut].mean(axis=1)-f[:,ctrl].mean(axis=1))
        return ((vec[:,mut].sum(axis=1)>=min_reads)&((vec[:,mut]>0).sum(axis=1)>=min_lib)&
                (z+.25>=fold*(a+.25))&(local>0))
    d['train_focal']=screen(arr['frag'],arr['core1000'],arr['flank'],TRAIN,8,3,2)
    d['test_focal']=screen(arr['frag'],arr['core1000'],arr['flank'],TEST,4,2,1.5)
    d['train_anti']=screen(arr['anti_frag'],arr['anti_core1000'],arr['anti_flank'],TRAIN,8,3,2)
    d['test_anti']=screen(arr['anti_frag'],arr['anti_core1000'],arr['anti_flank'],TEST,4,2,1.5)
    d['train_test_focal']=d.train_focal&d.test_focal
    d['train_test_anti']=d.train_anti&d.test_anti
    # Compact table for review, with exact library profiles retained separately.
    info=x[['chrom','start','end','context','host_id','host_name','host_strand']]
    pd.concat([info,d],axis=1).to_parquet(RES/'tile_per_window.parquet',index=False,compression='zstd')
    return d


def frequency(x,d):
    out=[]
    s=subsets(x)
    for split in FOLDS:
        for kind in ['gain','loss']:
            for label,mask in s.items():
                for flag in FLAGS+['all','ac_loss','no_ac_loss']:
                    zmask = mask&x[kind+split]
                    if flag=='ac_loss': zmask &= x.flag_ac_loss
                    elif flag=='no_ac_loss':zmask &= ~x.flag_ac_loss
                    elif flag!='all': zmask &= x['flag_'+flag]
                    z=d.loc[zmask]
                    if not len(z):continue
                    rec=dict(split=split,direction=kind,subset=label,flag=flag,n=len(z))
                    for condition in ['ctrl','mut']:
                        for k in ['frag','plus_frag','minus_frag','anti_frag','host_frag','junction']:
                            raw=z[f'{condition}_{k}_raw'];n=z[f'{condition}_{k}_nlib']
                            rec[f'n_{condition}_{k}_any']=int(raw.gt(0).sum())
                            rec[f'n_{condition}_{k}_5in3']=int((raw.ge(5)&n.ge(3)).sum())
                            rec[f'n_{condition}_{k}_20in4']=int((raw.ge(20)&n.ge(4)).sum())
                            rec[f'raw_{condition}_{k}']=raw.sum(min_count=1)
                    for k in ['strict_up','strict_down','mut_only','zero_both','mut_repeat_only','ctrl_repeat_only',
                              'single_direction','both_directions','train_focal','test_focal','train_test_focal',
                              'train_anti','test_anti','train_test_anti']:
                        rec['n_'+k]=int(z[k].sum())
                    rec['n_effect_positive']=int(z.effect_frag.gt(0).sum())
                    rec['n_focal_positive']=int(z.effect_focal.gt(0).sum())
                    rec['n_pair_up_all']=int(z.n_pair_up.eq(7).sum())
                    for k in ['zero_both','mut_repeat_only','train_test_focal','train_test_anti']:
                        target=x.loc[z.index[z[k]]]
                        rec['DNA_adult_'+k]=target['total_adult'+split].mean()
                        rec['DNA_normal_'+k]=target['total_normal'+split].mean()
                    rec['DNA_adult_all']=x.loc[z.index,'total_adult'+split].mean()
                    rec['DNA_normal_all']=x.loc[z.index,'total_normal'+split].mean()
                    out.append(rec)
    write(pd.DataFrame(out),RES/'tile_detection.tsv.gz',compression='gzip')


if __name__=='__main__':
    x,meta,arr,b,n,j=load()
    print('loaded',len(x),'windows',b.shape,flush=True)
    raw(x,meta,arr)
    print('raw contrasts complete',flush=True)
    q=per_window(x,meta,arr,b)
    frequency(x,q)
    print('detection complete',flush=True)
