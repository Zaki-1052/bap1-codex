# investigations/tet_reference/code/chemistry.py
"""Spike-in calibration as a sensitivity. Endogenous applicability is unknown."""
from technical import *
import argparse
SAMPLES={'TK':(ORDER[1],ORDER[0]),'WT1':(ORDER[3],ORDER[2]),'WT2':(ORDER[5],ORDER[4])}
DEFS=['all','quality','quality_cg','quality_per_site','quality_plus','quality_minus']

def calibration(samples):
    rows=[]; tables={}
    for tag in samples:
        pair=SAMPLES[tag]
        for assay,run in zip(['BS','Ox'],pair):
            d=read(O/f'{run}_spikes.tsv')
            off=read(O/f'{run}_offsets.tsv')
            assert d.run.eq(run).all() and not d.duplicated(['sequence','strand','offset']).any()
            for key in DEFS:
                n='n' if key=='all' else 'n_high'
                c='C' if key=='all' else 'C_high'
                use=d[n].gt(0)
                if key=='quality_cg':use &= d.cg
                if key=='quality_plus':use &= d.strand.eq('+')
                if key=='quality_minus':use &= d.strand.eq('-')
                for state,a in d[use].groupby('state'):
                    if key=='quality_per_site':a=a[a[n]>=20]
                    if len(a)==0:continue
                    rate=(a[c]/a[n]).mean() if key=='quality_per_site' else a[c].sum()/a[n].sum()
                    rows.append(dict(sample=tag,run=run,assay=assay,key=key,state=state,n_positions=len(a),reads=off.reads.sum(),bases=a[n].sum(),kept_C=a[c].sum(),rate=rate))
    stats=pd.DataFrame(rows)
    for (tag,key),d in stats.groupby(['sample','key']):
        assert len(d)==6
        y=d.pivot(index='assay',columns='state',values='rate').loc[['BS','Ox'],['C','5mC','5hmC']].to_numpy()
        mat=y[:,1:]-y[:,:1]
        assert np.linalg.cond(mat)<10
        tables[tag,key]=(np.linalg.inv(mat),y[:,0])
    print(stats[stats.key=='quality'].to_string(index=False),flush=True)
    return stats,tables

def calibrated_h(frame,label,corr):
    b=frame[[label+'_s',label+'_m']].to_numpy()
    if corr is None:return b[:,0]-b[:,1]
    inv,intercept=corr
    return ((b-100*intercept)@inv.T)[:,1]

def main(control):
    base='both' if control=='both' else control
    ids=['WT1','WT2'] if base=='both' else [base]
    labels=['wt1','wt2'] if base=='both' else ['wt']
    rates,coeff=calibration(['TK']+ids)
    write(rates,O/f'spike_{base}_rates.tsv')
    d=read(O/f'technical_{base}_by_chrom.tsv.gz')
    support='six' if base=='both' else 'single'
    d=d[d.support.eq(support)]
    rows=[]
    for (mode,layer,weight,group),data in d.groupby(['mode','layer','weight','group']):
        windows={w:derive(a) for w,a in data.groupby('window')}
        for key in ['none']+DEFS:
            table={}
            for win,(vals,n,e,b) in windows.items():
                y=calibrated_h(vals,'tk',coeff.get(('TK',key)))
                ct=np.stack([calibrated_h(vals,lab,coeff.get((tag,key))) for tag,lab in zip(ids,labels)])
                h=y-ct.mean(axis=0)
                if key=='none':
                    ref='delta_h_mean' if base=='both' else 'delta_h'
                    assert np.allclose(vals[ref],h,equal_nan=True)
                table[win]=(h,n,e,b)
            if 'core' in table and 'flank' in table:
                u,v=table['core'],table['flank']
                table['spatial']=(u[0]-v[0],min(u[1],v[1]),u[2],u[3])
            for win,(z,n,e,b) in table.items():
                if e<15:continue
                lo,hi=np.quantile(z[1:],[.025,.975]) if b>=10 else (np.nan,np.nan)
                rows.append(dict(control=base,mode=mode,layer=layer,weight=weight,group=group,window=win,correction=key,n=n,regions=e,delta_h=z[0],lo=lo,hi=hi))
    result=pd.DataFrame(rows)
    write(result,O/f'spike_{base}_sensitivity.tsv.gz')
    print(result.query("weight=='region' and layer=='dyad' and group in ['long_both','pc_late','pc_early','early_low_CGI']").pivot(index=['mode','group','window'],columns='correction',values='delta_h').round(2).to_string())

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--control',choices=['WT1','WT2','both'],default='both')
    main(ap.parse_args().control)
