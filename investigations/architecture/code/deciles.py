# investigations/architecture/code/deciles.py
"""Quantify extremes of the independent range distribution and outlier influence."""
from omics import *
def run():
    d,_=load()
    y=np.stack([v for v in by_group(omics(d)['hmc'])],axis=1)
    z0=read('public_u10_near.tsv.gz').set_index('idx').loc[d.index]
    inc=(z0.B56-z0.B14).to_numpy()
    area=d.join(read('site_counts.tsv').set_index('idx'))
    ok=area.n_common.ge(100).to_numpy()
    masks={'all':ok,'except_chr10':ok&~d.chrom.eq('chr10').to_numpy(),
           'high_support':ok&area.n_common.ge(5000).to_numpy(),
           'trim_extremes':ok&(np.abs(y.mean(axis=2)@CON['interaction'])<3)}
    rows=[]
    for target,keep in masks.items():
        pos=d.chrom.to_numpy()[keep];w=inc[keep];v=y[keep]
        q=pd.qcut(w,10,labels=False)
        ch=pd.get_dummies(pos,dtype=float).to_numpy()
        draws=np.random.default_rng(6115).multinomial(ch.shape[1],np.repeat(1/ch.shape[1],ch.shape[1]),3500)
        def sample(j):
            b=ch[q==j]
            return (draws@(b.T@v[q==j].mean(axis=2)))/(draws@b.sum(axis=0))[:,None]
        boot=sample(0)-sample(9)
        for k,c in CON.items():
            delta=v.mean(axis=2)@c
            contrast=v[q==0].mean(0)-v[q==9].mean(0)
            low,high=np.quantile(boot@c,[.025,.975])
            rows.append(dict(sensitivity=target,contrast=k,bins=len(q),n_low=(q==0).sum(),n_high=(q==9).sum(),
                             lowest=delta[q==0].mean(),highest=delta[q==9].mean(),r=np.mean(z(w)*z(delta)),rho=rho(w,delta),
                             **welch(contrast,c),chr_lo=low,chr_hi=high))
    table=pd.DataFrame(rows)
    write(table,'decile_effects.tsv')
    print(table.query("sensitivity=='all' or contrast=='interaction'").round(4).to_string(index=False))
if __name__=='__main__':run()
