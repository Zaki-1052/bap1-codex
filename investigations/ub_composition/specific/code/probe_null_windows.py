# research/investigations/ub_composition/specific/code/probe_null_windows.py
# Probe: what drives reproducible heterogeneity in quiet null windows? (global quiet reference q01_shift)
import sys; sys.path.insert(0,'/data2/codex/research/investigations/ub_composition/specific/code')
import numpy as np, pandas as pd, specific as S
D=S.DATES
sh=pd.read_csv('results/date_shifts.tsv',sep='\t')
Nm,Nc=sh.N_mut.values,sh.N_ctrl.values; p=1/((Nm+Nc)/2); q=sh.q01_shift.values
n=pd.read_csv('/data2/codex/work/scratch/opus/specific/null_v2_me3_q01_primary.tsv.gz',sep='\t')
n=n[n['T']>=10].reset_index(drop=True)
M=n[[f'm_{d}' for d in D]].values.astype(float); C=n[[f'c_{d}' for d in D]].values.astype(float)
E=np.log2((M/Nm+p)/(C/Nc+p))-q
n['A']=E[:,[0,1]].mean(1); n['B']=E[:,[2,3]].mean(1)
print('corr A,B all null windows',np.corrcoef(n.A,n.B)[0,1].round(3))
# overlap with DiffBind up/down peaks and genic fraction via label overlay
_z=np.load('/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz'); z={k:_z[k] for k in _z.files if k.startswith(('ovl_','lab_'))}
up=[];dn=[];gen=[];span=[]
for r in n.itertuples():
    o=z[f'ovl_{r.chrom}'][r.start//50:r.end//50]; l=z[f'lab_{r.chrom}'][r.start//50:r.end//50]
    up.append((o==1).mean()); dn.append((o==2).mean()); gen.append((l==1).sum()/max(((l==0)|(l==1)).sum(),1)); span.append(r.end-r.start)
n['f_up']=up; n['f_down']=dn; n['f_genic']=gen; n['span']=span; n['qfrac']=n.quiet_bins*50/n.span
print('windows overlapping DiffBind up', (n.f_up>0).mean().round(3),'down',(n.f_down>0).mean().round(3))
n['H']=n.B
for col in ['f_up','f_down','f_genic','qfrac','T']:
    print(col,'spearman with B (held)',round(n[col].corr(n.B,method='spearman'),3),' with A',round(n[col].corr(n.A,method='spearman'),3))
lo=n.A<=n.A.quantile(.05); hi=n.A>=n.A.quantile(.95)
for nm,m in [('loss5',lo),('gain5',hi),('all',np.ones(len(n),bool))]:
    s=n[m]; print(nm,len(s),'B mean',s.B.mean().round(3),'f_up>0',(s.f_up>0).mean().round(3),'f_down>0',(s.f_down>0).mean().round(3),'genic',s.f_genic.mean().round(3),'qfrac',s.qfrac.mean().round(3),'T med',s['T'].median().round(1))
# excluding windows touching any DiffBind peak
m0=(n.f_up==0)&(n.f_down==0)
nn=n[m0]; lo=nn.A<=nn.A.quantile(.05); hi=nn.A>=nn.A.quantile(.95)
print('no DiffBind overlap',len(nn),'held loss5',nn[lo].B.mean().round(3),'gain5',nn[hi].B.mean().round(3),'corrAB',np.corrcoef(nn.A,nn.B)[0,1].round(3))
# spatial: chromosome-level and 1 Mb-level means of held-out excess
n['mb']=n.start//1_000_000
print(n.groupby('chrom').B.agg(['mean','size']).round(3).T.to_string())
g=n.groupby(['chrom','mb']).agg(A=('A','mean'),B=('B','mean'),k=('A','size'))
g=g[g.k>=5]
print('1Mb bins with >=5 windows',len(g),'corr of bin means A vs B',np.corrcoef(g.A,g.B)[0,1].round(3))
print('top 1Mb bins by mean(A+B)/2'); g['AB']=(g.A+g.B)/2; print(g.sort_values('AB').head(12).round(3).to_string()); print(g.sort_values('AB').tail(12).round(3).to_string())
n.to_csv('/data2/codex/work/scratch/opus/specific/probe_null_windows.tsv.gz',sep='\t',index=False)
