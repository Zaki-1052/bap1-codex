# investigations/noncg/code/paired_validation.py
"""Coverage- and selection-sensitive summaries for the pilot non-CG response."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import h5py
from pilot_quantify import read_core,row_sum,TRACKS,METHODS,SIDS,OUT,AUT,load,rate
from pair_sites import PAIRS,TAGS,COMPS
from panel_features import get_frame,HIST,MORE,RESULT

PAIR_IDS=list(range(1,5))
assert [COMPS[i] for i in PAIR_IDS]==[(0,2),(0,3),(1,2),(1,3)]
COLS=['row','chr','start','end','group','Fold','FDR','signal_ok','core_cre','core_artifact','n_same','black_100k',
      'cre_100k','nref','nref_200','nref_300','nref_500','nref_1000','ncg','cg_coverage','GCpct','n_CAC','n_CTC','n_CC',
      'cg_mc_log2fc','residual','block5M','overlap_gene','overlap_K119ub','overlap_K119ub_up','overlap_K119ub_down',
      'adult_mCG_diff','adult_hCG_diff','adult_modCG_diff','adult_mCG_ctrl','adult_hCG_ctrl',
      'adult_female_mCG_diff','adult_female_modCG_diff',
      'adult_ub_log','adult_ac_log','adult_atac_log','adult_me3_log','adult_k36me2_log',
      'adult_gst_log','adult_gst_diff','adult_gst_250724_log','adult_gst_250917_log','adult_gst_260404_log','P12_gst_log','P13_gst_log']
def read_matches(t,method):
    pieces=[]
    for chrom in AUT:
        with h5py.File(PAIRS/f'{chrom}.h5','r') as f:
            assert list(f.attrs['contexts'])==TAGS
            ids=t.loc[t.chr==chrom,'row'].to_numpy()
            idx=np.flatnonzero(np.isin(f['row'][:],ids))
            assert np.array_equal(f['row'][:][idx],ids)
            pieces.append((ids,f[f'{method}/n'][:][idx],f[f'{method}/d'][:][idx]))
    order=np.argsort(np.concatenate([x[0] for x in pieces]))
    assert np.array_equal(np.concatenate([x[0] for x in pieces])[order],t.row)
    return (np.concatenate([x[i] for x in pieces])[order] for i in (1,2))

def splitsets(mark,t):
    ref=t.nref_200 if mark=='GST401' else t.nref
    supported=(t.ncg>=2)&(t.cg_coverage>=.75)
    keep=t.signal_ok
    sets={'autosome_noncre':~t.core_cre,
          'clean':keep,'tight':keep&~t.black_100k&~t.cre_100k&(t.n_same==0),
          'CpGabsent':keep&(ref==0),'CpGlow':keep&ref.between(1,3),'CpGmoderate':keep&ref.between(4,10),
          'CpGhigh':keep&(ref>10),'GC40':keep&(t.GCpct<40),
          'GC40to50':keep&t.GCpct.between(40,50),'GChi':keep&(t.GCpct>50)}
    if mark in ('GST401','GSTbroad'):
        sets.update({'gene':keep&(t.overlap_gene>0),'outside':keep&(t.overlap_gene==0),
             'Cg_mCdown':keep&supported&(t.adult_mCG_diff<0),'Cg_mCup':keep&supported&(t.adult_mCG_diff>0),
             'Cg_mCstable1pp':keep&supported&(t.adult_mCG_diff.abs()<=1),
             'Cg_modCstable1pp':keep&supported&(t.adult_modCG_diff.abs()<=1),
             'Cg_modCstable1pp_mCstable1pp':keep&supported&(t.adult_modCG_diff.abs()<=1)&(t.adult_mCG_diff.abs()<=1),
             'Cg_modCdown':keep&supported&(t.adult_modCG_diff<0),
             'UBnoOverlap':keep&(t.overlap_K119ub==0),'UBnoDiff':keep&((t.overlap_K119ub_up+t.overlap_K119ub_down)==0),
             'UBdiffSmall':keep&(t.adult_ub_log.abs()<.25),
             'UBopposed':keep&(t.adult_ub_log*t.Fold<0),
             'modest_marks':keep&(t.adult_ub_log.abs()<.25)&(t.adult_ac_log.abs()<.25)&(t.adult_me3_log.abs()<.25)&(t.adult_atac_log.abs()<.25)})
    if mark=='GST401':
        for k in ('CpGabsent','CpGlow','CpGmoderate','CpGhigh'):
            sets[k]=sets[k]&((t.end-t.start)==401)
        sets['exact401']=keep&((t.end-t.start)==401)
        sets.update({'CpGabsent601':keep&(t.nref_300==0),'CpGabsent1001':keep&(t.nref_500==0),
                     'CpGabsent2001':keep&(t.nref_1000==0),'CpGabsent_UBnoDiff':keep&(ref==0)&((t.end-t.start)==401)&((t.overlap_K119ub_up+t.overlap_K119ub_down)==0),
                     'sec56_CGincr':keep&(t.cg_mc_log2fc>0),'sec56_CGnotincr':keep&(t.cg_mc_log2fc<=0),
                     'sec56_CGnotincr_CGp':keep&(t.cg_mc_log2fc<=0)&(ref>0)})
    return sets

def blocked_summary(t,selection,n_total,nn,mm,meth,ctx,zone):
    """Sample-specific weighted averages. Delete-one chromosome estimates preserve within-chromosome dependence."""
    out=[]
    chrom=t.chr.str.removeprefix('chr').astype(int).to_numpy()
    for label,mask in selection.items():
        for group in ['up','down','invariant']:
            j=np.flatnonzero(mask.to_numpy()&(t.group.to_numpy()==group))
            if not len(j): continue
            n,m=nn[j],mm[j]
            cn=np.bincount(chrom[j],minlength=20)[1:]
            if n.ndim==1:
                n=n[:,None];m=m[:,None]
            bychr_n=np.vstack([np.bincount(chrom[j],weights=k,minlength=20)[1:] for k in n.T]).T
            bychr_m=np.vstack([np.bincount(chrom[j],weights=k,minlength=20)[1:] for k in m.T]).T
            msum=bychr_m.sum(0);nsum=bychr_n.sum(0)
            rates=rate(nsum,msum)
            loo=rate(nsum-bychr_n,msum-bychr_m)
            if zone=='individual':
                est=rates[2:].mean()-rates[:2].mean()
                jack=loo[:,2:].mean(1)-loo[:,:2].mean(1)
                within=np.isfinite(rate(n,m)).all(1)
                per=rate(n[within],m[within])
                per=per[:,2:].mean(1)-per[:,:2].mean(1)
                extra=dict(zip(SIDS,rates))
            elif zone=='matched_pair':
                est=rates[PAIR_IDS].mean()
                jack=loo[:,PAIR_IDS].mean(1)
                within=(n[:,PAIR_IDS]>0).any(1)
                per=rate(n[within][:,PAIR_IDS].sum(1),m[within][:,PAIR_IDS].sum(1))
                extra=dict(zip(['ctrl_3200_minus_3139','m3201_c3139','m3391_c3139','m3201_c3200','m3391_c3200','mut_3391_minus_3201','common4'],rates))
                extra['n_common4_sites']=nsum[-1]
                extra['n_common4_loci']=(n[:,-1]>0).sum()
                extra['min_paired_sites']=nsum[PAIR_IDS].min()
                extra['max_paired_sites']=nsum[PAIR_IDS].max()
                extra['n_pair_loci_all']=(n[:,PAIR_IDS]>0).all(1).sum()
            else:
                raise ValueError(zone)
            se=np.sqrt((len(jack)-1)/len(jack)*np.sum((jack-jack.mean())**2))
            out.append(dict(method=meth,context=ctx,aggregation=zone,subset=label,group=group,
                            n_input=n_total[group],n_selected=len(j),n_chrom=(cn>0).sum(),
                            n_locus=within.sum(),n_positive=(per>1e-7).sum(),n_zero=(np.abs(per)<=1e-7).sum(),n_negative=(per< -1e-7).sum(),
                            delta_pp=est,jack_chr_se=se,jack_chr_low=est-1.96*se,jack_chr_high=est+1.96*se,
                            min_leave_chr=np.min(jack),max_leave_chr=np.max(jack),
                            locus_mean_pp=per.mean() if len(per) else np.nan,
                            locus_median_pp=np.median(per) if len(per) else np.nan,**extra))
    return out

def aggregate(mark):
    t=get_frame(mark,columns=COLS)
    sets=splitsets(mark,t)
    total=t.loc[~t.core_cre].group.value_counts().to_dict()
    summary=[]
    n,m=read_core(t.row)
    for j,method in enumerate(METHODS):
        a,d=read_matches(t,method)
        for ctx,indices in [('CAC',[0]),('CA',[0,1,2,3]),('CTC',[5]),('CC',[4]),('CAA',[1]),('CAG',[2]),('CAT',[3])]:
            nn,mm=row_sum(n[:,4*j:4*j+4],ctx),row_sum(m[:,4*j:4*j+4],ctx)
            nn_pair,mm_pair=a[:,:,indices].sum(2),d[:,:,indices].sum(2)
            assert np.all(nn_pair[:,-1]<=nn.min(axis=1))
            for pair_id,(i,k) in enumerate(COMPS):
                assert np.all(nn_pair[:,pair_id]<=np.minimum(nn[:,i],nn[:,k]))
            subsets=sets if ctx in ('CAC','CC','CA','CTC') else {k:v for k,v in sets.items() if k in ['clean','autosome_noncre','CpGabsent']}
            summary+=blocked_summary(t,subsets,total,nn,mm,method,ctx,'individual')
            summary+=blocked_summary(t,subsets,total,nn_pair,mm_pair,method,ctx,'matched_pair')
    x=pd.DataFrame(summary)
    x.insert(0,'feature',mark)
    return x

if __name__=='__main__':
    all_rows=[]
    for mark in ['GST401','GSTbroad','K119ub','K27ac','ATAC']:
        x=aggregate(mark)
        print(x.loc[(x.aggregation=='matched_pair')&(x.context=='CAC')&x.subset.isin(['clean','CpGabsent','sec56_CGnotincr']),
                    ['feature','method','subset','group','n_input','n_selected','n_locus','delta_pp','jack_chr_se','min_paired_sites','common4','n_common4_sites','locus_mean_pp']].to_string(index=False),flush=True)
        all_rows.append(x)
    pd.concat(all_rows,ignore_index=True).to_csv(OUT/'pilot_pair_summary.tsv.gz',sep='\t',index=False,na_rep='NA',float_format='%.9g')
