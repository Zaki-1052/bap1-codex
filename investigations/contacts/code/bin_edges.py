# investigations/contacts/code/bin_edges.py
"""Distinguish the Figure 4G historical binning convention from BED binning."""
from common import *

def main():
    info()
    peaks=pd.read_csv(OUT/'direction_peaks.tsv.gz',sep='\t')
    b=peaks[['chrom','Peak_Start','Peak_End']].rename(columns={'Peak_Start':'start','Peak_End':'end'})
    np.testing.assert_equal(clear(b.assign(start=b.start-1)),peaks.clean.to_numpy())
    peaks['legacy_mask_clean']=clear(b)
    differences=peaks.loc[(peaks.legacy_mask_clean!=peaks.clean)|(peaks.b25_bed!=peaks.b25)]
    cols=['timepoint','chrom','start','end','Peak_Start','Peak_End','Fold','FDR','legacy_mask_clean','clean','b25','b25_bed']
    print(differences[cols].to_string(index=False))
    tsv(differences[cols],'direction_edge_cases.tsv')
    stats=[]
    for age in AGES:
        q=peaks[(peaks.timepoint==age)&(peaks.FDR<.05)]
        pc=homer(age)[['chrom','start','ctrl']]
        for source in ['b25','b25_bed']:
            t=q.groupby(['chrom',source]).Fold.mean().rename('fold').reset_index().rename(columns={source:'start'})
            x=t.merge(pc,on=['chrom','start'],how='inner',validate='one_to_one')
            for name,m in [('gain',x.fold>0),('loss',x.fold<0)]:
                v=x[m]
                stats.append([age,source,name,len(v),sum(v.ctrl>0.),v.ctrl.median()])
    out=pd.DataFrame(stats,columns=['age','coordinate','direction','bins','n_positive','median'])
    print(out.to_string(index=False));tsv(out,'direction_coordinate_sensitivity.tsv')
if __name__=='__main__':main()
