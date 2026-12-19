# investigations/tet_reference/code/lowdepth.py
"""Illustrative conditional bias when latent fractions equal the WT MLE.
This is not an estimate of depth or a correction of the KO measurements.
"""
from genes import primary,gene_groups
from spatial import *
from scipy.stats import binom
def bias(m,s,b,o):
    # Expected published fractions minus latent values under a two-channel
    # constrained binomial MLE at independent depths b and o.
    q=np.zeros_like(m)
    for i in range(b+1):
        for j in range(o+1):
            if j/o<=i/b:continue
            q+=(j/o-i/b)*binom.pmf(i,b,s)*binom.pmf(j,o,m)
    return q

def grid_mle():
    # Precompute upper biased signal for a dense latent surface.
    m,s=np.meshgrid(np.arange(501)/500,np.arange(501)/500,indexing='ij')
    return {(b,o):bias(m,s,b,o) for b,o in [(1,1),(1,2),(2,1),(2,2),(3,3),(5,5)]}

def collect():
    surface=grid_mle()
    q=sections()
    rows=[]
    for chrom in AUTO:
        p,x,ev=get_grid(chrom)
        ok=np.isfinite(x[:,:,:,0]).all(2)
        take=ok.any(1)&(ev[:,:,0]>=0).all(1)
        support=ok[take]
        wt=x[take,:,2]
        tk=x[take,:,3]
        def pair(value):
            return np.where(support,value,0).sum(1)/support.sum(1)
        m=wt[:,:,0].clip(0,1).astype('f8')
        s=wt.sum(2).clip(0,1).astype('f8')
        i,j=[np.nan_to_num(z*500).round().astype(int) for z in [m,s]]
        values={'wm':pair(m),'ws':pair(s),'tm':pair(tk[:,:,0]),'ts':pair(tk.sum(2))}
        for label,r in [('wt',wt),('tk',tk)]:
            k,l=r[:,:,0],r[:,:,1]
            values[label+'_vertex']=pair((l==1)|((l==0)&((k==1)|(k==0))))
        for (b,o),grid in surface.items():
            values[f'b{b}o{o}']=pair(grid[i,j])
        exact=pair(m*(1-s))
        assert np.abs(exact-values['b1o1']).max()<.0021
        values['b1o1']=exact
        rows.append(aggregate(p[take],np.column_stack(list(values.values())),q[q.chrom==chrom],list(values)))
        print(chrom,len(rows[-1]),flush=True)
    return pd.concat(rows)

if __name__=='__main__':
    d=collect()
    e=read(O/'elements.tsv.gz')
    g,_=primary()
    results=[]
    for window in ['gene','core','flank']:
        z=d[d.window==window].sort_values('id').set_index('id')
        if window=='gene':
            groups=gene_groups(g)
            ok=z.n>0
        else:
            groups=panels(e)
            ok=(z.n>0)&(d[d.window==('flank' if window=='core' else 'core')].sort_values('id').set_index('id').n>0)
        for name,sub in groups:
            select=sub&ok
            m=z[select].mean(numeric_only=True)
            results.append(dict(group=name,window=window,num=select.sum(),observed_h=(m.ts-m.tm)-(m.ws-m.wm),observed_m=m.tm-m.wm,observed_s=m.ts-m.ws,**m))
    out=pd.DataFrame(results)
    write(out,O/'lowdepth.tsv')
    print(out[out.group.isin(['long_both','long_neither','DMV','pc_late','pc_both','pc_early','gc_late_pc_late'])].round(2).to_string(index=False))
