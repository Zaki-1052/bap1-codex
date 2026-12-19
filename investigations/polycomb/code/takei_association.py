# investigations/polycomb/code/takei_association.py
"""Evaluate imaging controls and the tissue compartment associations in distinct 200-kb regions."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge

from helpers import AUTO, TAB, hash_file, read, write
from takei_reference import MEDIAN, FRACTION, TYPE
from takei_tiles import LAB

CELLS=list(TYPE.values())
REPRESSIVE=['H3K27me2','H3K27me3','H3K9me3','H4K20me3','LaminB1']
ACTIVE=['H3K27ac','H3K4me3','RNAPIISer5-P','SF3A66']
MAIN=REPRESSIVE+ACTIVE
SECONDARY=['H3K36me2','H3K36me3','H2AK119u1','RING1B','BRD4','JARID2','EZH2','SUZ12']
CONTROL=dict(H3K27me3=['me3_c','P21','P7'],H3K27ac=['ac_c','P21_ac','P7_ac'],
   H3K9me3=['P21_k9','P7_k9'],H3K36me2=['k36me2_c','P21_k36','P7_k36'],
   H3K36me3=['k36me3_c','P21_k36tri','P7_k36tri'],H2AK119u1=['ub_c'],RING1B=['ring_c'],
   SF3A66=['rna_c','ac_c'])
CONTROL['RNAPIISer5-P']=['rna_c','ac_c']
SEQUENCE=['gc','cg_rate','hidden','start_count','gene_count','gene_size','exposure']
BASELINE=SEQUENCE+['ac_c','ub_c','atac_c','pc_c','rna_c']
NORMAL=BASELINE+['P7','P21','P21_k36','P21_ac']
POST=NORMAL+['ac_d','ub_d','atac_d']
TARGETS=['me3_d','early_me3_d','age_interaction','k36me2_d','ac_d','rna_d']


def load_profile(mode='median'):
    ref={'median':MEDIAN,'fraction':FRACTION}[mode]
    for src,proof,field in [(ref,'takei_retained.tsv','sha'),(LAB,'takei_core_products.tsv','sha256')]:
        v=read(TAB/proof)
        assert hash_file(src)==v.loc[v.path.map(lambda f:Path(f).name==src.name),field].item()
    lab=pd.read_parquet(LAB,use_threads=False)
    panel=pd.read_parquet(ref,use_threads=False)
    lab=lab[lab.eligible].reset_index(drop=True)
    assert lab.bin_id.is_unique and lab.complete.all()
    lab['age_interaction']=lab.me3_d-lab.early_me3_d
    lab['active_period']=lab.P21_ac-lab.P7_ac
    frames=[lab]
    for cell in CELLS:
        y=panel[panel.cell_type.eq(cell)].set_index('bin_id').loc[lab.bin_id]
        for field in ['start','end','chrom','n_loci']:
            np.testing.assert_array_equal(lab[field],y[field])
        frame=y[MAIN+SECONDARY].reset_index(drop=True)
        assert np.isfinite(frame.to_numpy()).all()
        frames.append(frame.add_prefix(cell+'_'))
    return pd.concat(frames,axis=1)


def scaled(q):
    x=np.asarray(q,dtype=float)
    assert np.isfinite(x).all()
    if x.std()==0:
        raise ValueError('zero-variance spatial measurement')
    return (x-x.mean())/x.std()


def effects(d):
    extra={}
    for variable in MAIN:
        x=scaled(d['Granule_'+variable])
        y=scaled(d['Purkinje_'+variable])
        g=scaled(d['Bergmann_'+variable])
        w=np.column_stack([scaled(d[c+'_'+variable]) for c in CELLS[1:]]).mean(axis=1)
        extra['rest_'+variable]=w
        extra['specific_'+variable]=x-w
        extra['PminusG_'+variable]=y-x
        extra['BminusG_'+variable]=g-x
    extra['Granule_pol_vs_speckle']=scaled(d['Granule_RNAPIISer5-P'])-scaled(d['Granule_SF3A66'])
    return pd.concat([d,pd.DataFrame(extra,index=d.index)],axis=1)


def association(d):
    targets=list(dict.fromkeys([*TARGETS,*sum(CONTROL.values(),[])]))
    fields=[f'{c}_{k}' for c in CELLS for k in MAIN+SECONDARY]
    fields+=['Granule_pol_vs_speckle']+[f'{t}_{k}' for t in ['specific','PminusG','BminusG'] for k in MAIN]
    values=d[fields+targets].to_numpy()
    assert np.isfinite(values).all()
    z=stats.rankdata(values,axis=0)
    x=StandardScaler().fit_transform(z)
    corr=x[:,:len(fields)].T@x[:,len(fields):]/len(x)
    pearson=StandardScaler().fit_transform(values)
    linear=pearson[:,:len(fields)].T@pearson[:,len(fields):]/len(x)
    # Full-chromosome leave-one-out limits. Recompute the ranks separately at every omission.
    jk=[]
    for chrom in AUTO:
        keep=d.chrom.ne(chrom).to_numpy()
        m=StandardScaler().fit_transform(stats.rankdata(values[keep],axis=0))
        jk.append(m[:,:len(fields)].T@m[:,len(fields):]/len(m))
    u=np.stack(jk)
    limit=stats.t.ppf(.975,len(AUTO)-1)*np.sqrt(((u-u.mean(axis=0))**2).sum(axis=0)*(len(AUTO)-1)/len(AUTO))
    rows=[]
    for i,f in enumerate(fields):
        for j,v in enumerate(targets):
            key=f.split('_',1)[1]
            rows.append(dict(source=f,target=v,n=len(d),nchr=d.chrom.nunique(),
                       control=v in CONTROL.get(key,[]),secondary=key in SECONDARY,
                       r=linear[i,j],rho=corr[i,j],low=corr[i,j]-limit[i,j],high=corr[i,j]+limit[i,j],
                       leave_low=u[:,i,j].min(),leave_high=u[:,i,j].max()))
    for f,v in [('Granule_H3K27me2','me3_d'),('Granule_H3K27me3','P21'),('Granule_RNAPIISer5-P','rna_c')]:
        np.testing.assert_allclose(corr[fields.index(f),targets.index(v)],stats.spearmanr(d[f],d[v]).statistic)
    return pd.DataFrame(rows)


def within_assay(d):
    # Keep this correlation matrix descriptive, to expose measurement covariance rather than test every pair.
    data=[]
    for cell in CELLS:
        fields=MAIN+SECONDARY
        q=d[[cell+'_'+k for k in fields]]
        u=q.corr(method='spearman').to_numpy()
        for i,k in enumerate(fields):
            for j,h in enumerate(fields):
                if i<j:
                    data.append(dict(cell=cell,x=k,y=h,n=len(d),rho=u[i,j]))
    return pd.DataFrame(data)


def supported(d):
    required=list(dict.fromkeys(POST+TARGETS+sum(CONTROL.values(),[])))
    return d.dropna(subset=required).reset_index(drop=True)


def main():
    records=[]
    structures=[]
    for v in ['median','fraction']:
        d=effects(supported(load_profile(v)))
        print(v,len(d),'complete',flush=True)
        a=association(d)
        records.append(a.assign(profile=v))
        structures.append(within_assay(d).assign(profile=v))
        print(a[a.control & a.source.str.startswith('Granule_')][['source','target','rho','low','high']].round(3).to_string(index=False))
        rows=a[a.source.isin(['Granule_'+k for k in MAIN]+['PminusG_H3K27me3','Granule_pol_vs_speckle'])&a.target.isin(TARGETS)]
        print(rows.pivot(index='source',columns='target',values='rho').round(3).to_string())
    all_results=pd.concat(records,ignore_index=True)
    assert not all_results.duplicated(['source','target','profile']).any()
    write(all_results,TAB/'takei_associations.tsv.gz')
    write(pd.concat(structures,ignore_index=True),TAB/'takei_covariance.tsv')


if __name__=='__main__':
    main()
