# investigations/noncg/code/spatial_ratio.py
"""Quantify relative GST changes and simple methylated-site density predictions around ATAC."""
from pathlib import Path
import os,re
import numpy as np
import pandas as pd
import pysam
from atac_integration import OUT,MAT,BASE,signals,selections
from pilot_extract import REF
from reagent_libraries import fit
from measure import fetch,tracks

def test_ratios():
    d=pd.read_csv(OUT/'spatial_GST_libraries.tsv',sep='\t',dtype={'batch':str})
    d=d.merge(tracks()[['track','replicate']],on='track',validate='many_to_one')
    out=[]
    d['log2ratio']=np.log2(d.core/d.flank)
    d['log2core']=np.log2(d.core)
    d['log2flank']=np.log2(d.flank)
    for (assay,grp,sub,stage),dat in d.groupby(['assay','group','subset','stage']):
        if grp=='other': continue
        ref=d[(d.assay==assay)&(d.group=='other')&(d.subset=='all')&(d.stage==stage)]
        for batch,g in [('primary',dat[dat.role=='primary']),*dat.groupby('batch')]:
            for measure in ['log2ratio','log2core','log2flank']:
                for control in [False,True]:
                    if control and sub!='all': continue
                    y=g[measure].to_numpy().copy()
                    if control: y-=ref.set_index('track').loc[g.track,measure].to_numpy()
                    res=fit(g.assign(log2ratio=y))
                    out.append(dict(assay=assay,group=grp,subset=sub,n=g.n.iloc[0],stage=stage,batch=batch,
                                    quantity=measure,relative_to_other=control,**res))
    tab=pd.DataFrame(out)
    tab.to_csv(OUT/'spatial_GST_tests.tsv',sep='\t',index=False,float_format='%.9g',na_rep='NA')
    a=tab.query("assay=='atac' and subset=='all' and group=='loss' and stage=='adult' and batch=='primary'")
    print(a.round(5).to_string(index=False))

def counts(d):
    motifs=np.zeros((len(d),2),dtype='i4')
    with pysam.FastaFile(str(REF)) as ref:
        for chrom,idx in d.groupby('chrom').indices.items():
            txt=ref.fetch(chrom).upper()
            for i in idx:
                center=int(d.center.iloc[i])
                for j,(a,b) in enumerate([(center-200,center+201),(center-2000,center-500),(center+501,center+2001)]):
                    # Count CAC or the reverse-complement GTG by C coordinate, including edge words.
                    nt=len(re.findall('(?=CAC)',txt[a:b+2]))+len(re.findall('(?=GTG)',txt[a-2:b]))
                    motifs[i,min(j,1)]+=nt
    return motifs

def calc():
    t=pd.read_parquet(BASE/'intervals.parquet')
    t=t[t.assay=='atac'].reset_index(drop=True)
    t.id=np.arange(len(t))
    with np.load(MAT/'atac.npz') as f:
        idx=np.searchsorted(f['row'],t.row)
        assert (f['row'][idx]==t.row).all()
        pp=f['pp'][idx][:,[0,2],8:16].astype('f8')/100
        nn=f['n'][idx][:,[0,2]].astype('f8')
    assert np.isfinite(pp).all()
    for k,tag in enumerate(['mc','hmc']):
        np.testing.assert_allclose(pp[:,:,4:,k].mean(2)-pp[:,:,:4,k].mean(2),t[['core_'+tag,'flank_'+tag]].to_numpy()/100,atol=1e-6)
    cen=fetch('atac','core',columns=['row','center','nref']).set_index('row').loc[t.row]
    near=fetch('atac','near',columns=['row','center','nref']).set_index('row').loc[t.row]
    wide=fetch('atac','local',columns=['row','center','nref']).set_index('row').loc[t.row]
    ref_cg=np.c_[cen.nref.to_numpy(),wide.nref.to_numpy()-near.nref.to_numpy()]
    assert (nn<=ref_cg).all()
    cac=counts(t)
    rates=pd.read_csv(OUT/'spatial_CH_libraries.tsv',sep='\t')
    rates=rates[(rates.context=='CAC')&rates.code.str.startswith('s')]
    by=[]
    scale=np.array([401,3000])/1000
    for rec,ix in selections(t):
        if rec['group']=='other': continue
        for method in ['emseq','wgbs']:
            a=rates[(rates.assay=='atac')&(rates.group==rec['group'])&(rates.subset==rec['subset'])&(rates.method==method)].set_index('code')
            assert len(a)==4
            fractions=a.loc[['s0','s1','s2','s3'],['core','flank']].to_numpy().reshape(2,2,2).mean(1)/100
            cac_density=fractions*cac[ix].mean(0)/scale
            for cgcount,marker in [(nn,'common'),(ref_cg,'reference')]:
                for chemical in ['5mCG','modCG']:
                    cgfrac=pp[ix,:,:,0] if chemical=='5mCG' else pp[ix].sum(3)
                    cg_density=(cgfrac*cgcount[ix,:,None]).mean(0).reshape(2,2,4).mean(2).T/scale
                    # Sensitivity calculation. Occupancy and symmetric methylation are not measured.
                    for weight in [0,.25,.5,1,2,4,10,np.inf]:
                        proxy=cg_density+weight*cac_density if np.isfinite(weight) else cac_density
                        core,flank=np.log2(proxy[1]/proxy[0])
                        by.append(dict(**rec,method=method,CpGs=cgcount.shape[0],support=marker,chemical=chemical,CAC_weight=weight,
                                       ctrl_core_CG=cg_density[0,0],mut_core_CG=cg_density[1,0],
                                       ctrl_flank_CG=cg_density[0,1],mut_flank_CG=cg_density[1,1],
                                       ctrl_core_CAC=cac_density[0,0],mut_core_CAC=cac_density[1,0],
                                       ctrl_flank_CAC=cac_density[0,1],mut_flank_CAC=cac_density[1,1],
                                       core_log2=core,flank_log2=flank,core_minus_flank=core-flank))
    b=pd.DataFrame(by).drop(columns='CpGs')
    b.to_csv(OUT/'spatial_density_scenarios.tsv',sep='\t',index=False,float_format='%.9g')
    print(b.query("group=='loss' and subset=='all' and method=='emseq' and support=='reference' and chemical=='5mCG'").round(5).to_string(index=False))
    # Region-level influence. The log transform is applied after adding a common pseudocount.
    all_intervals=pd.read_parquet(BASE/'intervals.parquet')
    z_all,gst=signals(all_intervals)
    z=z_all[all_intervals.assay.eq('atac').to_numpy()]
    assert np.array_equal(t.row,all_intervals.loc[all_intervals.assay=='atac','row'])
    output=[]
    for rec,ix in selections(t):
        for batch,j in [('primary',(gst.stage=='adult')&(gst.role=='primary')),
                        ('250724',gst.batch.eq('250724')),('250917',gst.batch.eq('250917'))]:
            ic=(j&gst.condition.eq('ctrl')).to_numpy()
            im=(j&gst.condition.eq('mut')).to_numpy()
            for pc in [.1,.25,1.]:
                delta=np.log2((z[ix][:,:,im].mean(2)+pc)/(z[ix][:,:,ic].mean(2)+pc))
                core,flank=delta[:,0],delta[:,2]
                c=core-flank
                output.append(dict(**rec,batch=batch,pseudocount=pc,mean_core=core.mean(),mean_flank=flank.mean(),
                                   median_core=np.median(core),median_flank=np.median(flank),median_diff=np.median(c),
                                   core_up_n=int((core>0).sum()),flank_up_n=int((flank>0).sum()),
                                   flank_exceeds_core_n=int((c<0).sum()),both_rise_n=int(((core>0)&(flank>0)).sum())))
    data=pd.DataFrame(output)
    data.to_csv(OUT/'spatial_GST_locus.tsv',sep='\t',index=False,float_format='%.9g')
    print(data.query("subset=='all' and batch=='primary'").round(4).to_string(index=False))
if __name__=='__main__':
    test_ratios()
    calc()
