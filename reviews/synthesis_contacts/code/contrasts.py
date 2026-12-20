# reviews/synthesis_contacts/code/contrasts.py
"""Use one log2 enrichment per library. Distinguish animal intervals and genomic sensitivity."""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

from anchors import OUT, AUTO, BANDS, PANELS, SAMPLE

RESULTS=OUT/'results'
METRICS=['enrichment','margins','preference']
LABELS=['short','middle','long','trans']
KEY=['sample','panel','scheme','band']
SUPPORT=pd.read_table(RESULTS/'support.tsv')
ORDER=['adult','P13','adult_minus_P13']


def all_counts():
    parts=[]
    for sample in SAMPLE:
        p=pd.read_table(OUT/f'data/{sample}_blocks.tsv.gz')
        assert set(p['sample'])=={sample} and not p.duplicated(KEY+['chr_a','chr_b']).any()
        assert len(p)==len(PANELS)*2*(19*3+171)
        assert ((p.chr_a!=p.chr_b)==p.band.eq('trans')).all()
        fit=pd.read_table(OUT/f'checks/{sample}_fits.tsv')
        assert len(fit)==114 and (fit.worst<2.e-6).all() and (fit.total_error<1.e-7).all()
        parts.append(p)
    d=pd.concat(parts,ignore_index=True)
    tab=[]
    for omit in ['none']+AUTO:
        z=d[(d.chr_a!=omit)&(d.chr_b!=omit)].groupby(KEY,as_index=False)[['observed','uniform','conditional','n_pairs']].sum()
        z['omit']=omit
        assert (z[['observed','uniform','conditional','n_pairs']]>0).all().all(),z[(z.observed==0)|(z.conditional==0)]
        z['enrichment']=np.log2(z.observed/z.uniform)
        z['margins']=np.log2(z.conditional/z.uniform)
        z['preference']=np.log2(z.observed/z.conditional)
        np.testing.assert_allclose(z.enrichment,z.preference+z.margins,atol=1.e-12)
        tab.append(z)
    x=pd.concat(tab,ignore_index=True)
    full=x[x.omit=='none'].copy()
    for (sample,scheme),a in full.groupby(['sample','scheme']):
        np.testing.assert_array_equal(a.set_index(['panel','band']).n_pairs.sort_index(),SUPPORT.set_index(['panel','band']).pairs.sort_index())
    x['age']=x['sample'].str.split('_').str[0]
    x['genotype']=x['sample'].str.split('_').str[1]
    full=x[x.omit=='none'].merge(SUPPORT.drop(columns='pairs'),on=['panel','band'],validate='m:1')
    full.to_csv(RESULTS/'by_library.tsv',sep='\t',index=False)
    return x


def allocations():
    w=np.full((20,6),-1/3)
    for idx,subset in enumerate(itertools.combinations(range(6),3)):
        w[idx,list(subset)]=1/3
    return w


def test(matrix):
    """matrix has one row per contrast and 12 columns in SAMPLE order."""
    cube=matrix.reshape((-1,4,3))
    estimates=cube.mean(axis=2)
    sem2=cube.var(axis=2,ddof=1)/3.
    changes=[]
    for age,coef in zip(ORDER,[[-1,1,0,0],[0,0,-1,1],[-1,1,1,-1]],strict=True):
        w=np.array(coef)
        est=estimates@w
        var=sem2@(w**2)
        df=var**2/((sem2**2)@(w**4/2))
        half=t.ppf(.975,df)*np.sqrt(var)
        assert np.isfinite(half).all()
        omit=[]
        for k in np.flatnonzero(w):
            for j in range(3):
                other=np.delete(cube[:,k,:],j,axis=1).mean(axis=1)
                omit.append(est+(other-estimates[:,k])*w[k])
        if age!='adult_minus_P13':
            j=0 if age=='adult' else 2
            alt=cube[:,j:j+2].reshape((-1,6))@allocations().T
            p=(np.abs(alt)>=np.abs(est[:,None])-1.e-12).mean(axis=1)
            a,b=estimates[:,j],estimates[:,j+1]
        else:
            # No pooled randomization across ages or permutation P for the interaction.
            p=np.full(len(matrix),np.nan)
            a=estimates[:,0]-estimates[:,2]
            b=estimates[:,1]-estimates[:,3]
        np.testing.assert_allclose(b-a,est,atol=1.e-12)
        changes.append(pd.DataFrame(dict(comparison=age,ctrl_log2=a,mut_log2=b,delta_log2=est,lo=est-half,hi=est+half,
            pct=100*np.expm1(np.log(2)*est),pct_lo=100*np.expm1(np.log(2)*(est-half)),pct_hi=100*np.expm1(np.log(2)*(est+half)),
            df=df,two_sided_fraction=p,leave_lib_min=np.min(omit,axis=0),leave_lib_max=np.max(omit,axis=0))))
    return changes


def combined_metrics(x):
    q=x.melt(id_vars=KEY+['omit'],value_vars=METRICS,var_name='metric').dropna()
    y=q.pivot(index=['sample','scheme','metric','omit'],columns=['panel','band'],values='value')
    mats=[y]
    derived={}
    for group in PANELS:
        for band in ['long','trans']:
            derived[group,'short_minus_'+band]=y[group,'short']-y[group,band]
    for other in ['ordinary','ac_top','next05_2']:
        for band in LABELS:
            derived['hub_minus_'+other,band]=y['hub',band]-y[other,band]
    for band in LABELS:
        derived['ordinary_minus_ac_ordinary',band]=y['ordinary',band]-y['ac_ordinary',band]
    xx=pd.DataFrame(derived)
    xx.columns.names=['panel','band']
    z=pd.concat([y,xx],axis=1)
    z=z.stack(level=['panel','band'],future_stack=True).rename('value')
    m=z.reset_index().pivot(index=['panel','band','scheme','metric','omit'],columns='sample',values='value')[SAMPLE]
    assert np.isfinite(m.to_numpy()).all()
    full=m.xs('none',level='omit')
    leave=np.stack([m.xs(c,level='omit').loc[full.index].to_numpy() for c in AUTO],axis=1)
    assert leave.shape==(len(full),19,12)
    samples=full.to_numpy()
    info=full.index.to_frame(index=False)
    rows=[]; jk=[]
    for a,coef in zip(test(samples),[[-1,1,0,0],[0,0,-1,1],[-1,1,1,-1]],strict=True):
        res=pd.concat([info,a],axis=1)
        effects=leave.reshape(len(full),19,4,3).mean(axis=-1)@np.array(coef)
        res['leave_chr_min']=effects.min(axis=1)
        res['leave_chr_max']=effects.max(axis=1)
        jk.append(pd.concat([res[['panel','band','scheme','metric','comparison']],pd.DataFrame(effects,columns=AUTO)],axis=1))
        rows.append(res)
    out=pd.concat(rows,ignore_index=True)
    pd.concat(jk,ignore_index=True).to_csv(RESULTS/'omit_chromosome.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    out.to_csv(RESULTS/'contrasts.tsv',sep='\t',index=False,na_rep='NA')
    sel=out[(out.scheme=='balanced')&out.panel.isin(['hub','ordinary','hub_joint','hub_nohox','ac_top','ac_ordinary','hub_minus_ordinary'])&
            out.band.isin(['short','long','trans','short_minus_trans'])]
    block=sel.pivot(index=['panel','band','comparison'],columns='metric',values='delta_log2')
    info2=sel[sel.metric=='preference'].set_index(['panel','band','comparison'])[['lo','hi','pct','pct_lo','pct_hi','two_sided_fraction','leave_chr_min','leave_chr_max']]
    table=block.join(info2)
    table.to_csv(RESULTS/'main.tsv',sep='\t',na_rep='NA')
    print('ICE log2 ratios, intervals and percentage change refer to preference, 3 vs 3 age-specific')
    print(table.loc[table.index.get_level_values('comparison')!='adult_minus_P13'].round(4).to_string())
    print('Complete file',len(out),'rows, includes raw counts, all sensitivities, and interactions')
    assert out['two_sided_fraction'].dropna().min()>=.1


if __name__=='__main__':
    combined_metrics(all_counts())
