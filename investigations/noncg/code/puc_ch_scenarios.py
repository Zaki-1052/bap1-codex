# investigations/noncg/code/puc_ch_scenarios.py
"""How sensitive could total pUC19 CH be to the extra DNA seen at CpGs?

Infer local depth only, never an unmeasured CH methylation rate. Estimate
the influence of a hypothetical mismatch between authentic and extra DNA.
"""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from control_qc import TARGET,OUT
from pilot_extract import sha256

root=Path(os.environ['REPOS'])
meta=pd.read_csv(OUT/'deep_meta.tsv',sep='\t').set_index('sample_id')
rows=[]
sources=[]
# Include terminal C as CH, matching the supplied number of non-CpG sites.
cyt=np.asarray([i for i,c in enumerate(TARGET) if c=='C' or c=='G'])
cp=np.asarray([i for i in cyt if TARGET[i:i+2]=='CG' or TARGET[i-1:i+1]=='CG'])
ch=np.setdiff1d(cyt,cp)
assert len(cp)==346 and len(ch)==1014
for sid,q in meta.iterrows():
    p,=list((root/'new/puc19_cpg').glob(f'*_adult_{sid}_*_pUC19_CpG.tsv'))
    sources.append(dict(path=str(p),sha256=sha256(p)))
    d=pd.read_csv(p,sep='\t')
    x=d.base.to_numpy()-1
    assert np.array_equal(x,cp)
    assert np.array_equal(d.strand.to_numpy(),np.where(np.asarray([TARGET[i] for i in x])=='C','F','R'))
    n=d.coverage.to_numpy()
    m=np.rint(n*d.freqC.to_numpy()/100)
    assert np.allclose(m.sum()/n.sum(),q.puc19_cpg_rate,atol=.000051)
    for label,a,b in [('junction',237,309),('extended',227,314),('padded',212,330)]:
        within=(x>=a)&(x<b)
        chmask=(ch>=a)&(ch<b)
        estimates=[]
        for strand,nt in [('F','C'),('R','G')]:
            s=d.strand.to_numpy()==strand
            which=np.array([TARGET[i]==nt for i in ch])
            # Interpolate observed depth and smooth across the suspicious segment excluding the entire extension.
            # The latter estimates background under a local linear-coverage assumption.
            ok=s&((x<227)|(x>=314))
            depth=np.interp(ch[which],x[s],n[s])
            background=np.interp(ch[which],x[ok],n[ok])
            estimates.append([depth.sum(),depth[chmask[which]].sum(),background[chmask[which]].sum()])
        total,observed,expected=np.sum(estimates,axis=0)
        extra=max(0,observed-expected)/q.puc19_ch_cov
        rows.append(dict(sample_id=sid,genotype=q.genotype,window=label,start=a,end=b,n_CpG_strands=within.sum(),n_CH_strands=chmask.sum(),
                         total_CH_cov=q.puc19_ch_cov,CH_depth_from_nearest_CpG_interpolation=total,
                         total_interpolated_over_reported=total/q.puc19_ch_cov,
                         interpolated_CH_window_cov=observed,interpolated_CH_background=expected,
                         scenario_extra_fraction_of_total_CH=extra,observed_puc19_CH_pct=100*q.puc19_ch_rate,
                         CpG_pct_in=100*m[within].sum()/n[within].sum(),CpG_pct_out=100*m[~within].sum()/n[~within].sum(),
                         apparent_bias_if_extra_CH_1pp_higher=extra,
                         apparent_bias_if_extra_CH_2pp_higher=extra*2))
pd.DataFrame(sources).to_csv(OUT/'puc_ch_inputs.tsv',sep='\t',index=False)
result=pd.DataFrame(rows)
result.to_csv(OUT/'puc_ch_scenarios.tsv',sep='\t',index=False,float_format='%.8g')
print(result.loc[result.window=='extended'].to_string(index=False))
print(result.groupby(['genotype','window'])[['scenario_extra_fraction_of_total_CH','observed_puc19_CH_pct','CpG_pct_out']].mean())
