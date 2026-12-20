# investigations/discordance/code/same_gene.py
"""Within a measured coding span, contrast CGs inside and outside full H2AK119ub gain intervals."""
import numpy as np
import pandas as pd
import sys,subprocess
from concurrent.futures import ThreadPoolExecutor
from regions import W,R,TAB,BIG,AUTO,read,write,KEY
from common import OUT,overlaps
from measure import bases
DEST=BIG/'genic'
STAGES=['P12','adult']

def select(chrom):
    g=pd.read_parquet(TAB/'genes_chemistry.parquet').query("clean_v2 and isolated and chrom==@chrom").copy()
    g=g.sort_values('start').reset_index(drop=True)
    assert (g.end.values[:-1]<=g.start.values[1:]).all()
    p=pd.read_parquet(TAB/'peaks_chemistry.parquet').query("clean_v2 and chrom==@chrom")
    genes=read(OUT/'genes.tsv.gz').set_index('gene_id')
    g['tss']=genes.loc[g.gene_id,'tss'].to_numpy()
    return g,p

def assign(chrom):
    g,p=select(chrom)
    ref,b,x,depth=bases(chrom)
    gp=np.searchsorted(g.start,b,side='right')-1
    valid=(gp>=0)&(b<g.end.to_numpy()[gp])
    gp,b,x,depth=gp[valid],b[valid],x[valid],depth[valid]
    assert np.all((b>=g.start.to_numpy()[gp])&(b<g.end.to_numpy()[gp]))
    prop=100*x[:,:,:3].astype(float)/depth[:,:,None]
    z=pd.DataFrame({'gene':g.row_id.to_numpy()[gp],'pos':b,'dist':abs(b-g.tss.to_numpy()[gp]),'min_depth':depth[:,8:].min(1)})
    for k in ['Up','Down','Invariant']:
        q=p.loc[p.Annotation.eq('K119ub_'+k)]
        z[k]=overlaps(b,b+1,q.start,q.end)
    assert not (z.Up&z.Down).any()
    assert not (z.Up&z.Invariant).any()
    # Disjoint arms in a common gene. Positive U calls are defined by another assay.
    q=read(OUT/'atac.tsv.gz')
    qa=q[(q.chrom==chrom)&q.clean]
    z['active']=overlaps(b,b+1,qa.start,qa.end)
    nd={}
    for i in range(16):
        for j,k in enumerate('MHT'):
            nd[k+str(i)]=prop[:,i,j].astype('f4')
    z=pd.concat([z,pd.DataFrame(nd)],axis=1)
    z.to_parquet(DEST/f'{chrom}.parquet',index=False,compression='zstd')
    print(chrom,'sites',len(z),'within gains',z.Up.sum(),flush=True)

def group_averages(x,index,cols):
    # Aggregate first at the gene by arm and strata levels. No sample enters a stratum and its own prediction.
    f=x.groupby(index,observed=True)
    d=f[cols].mean().astype('f8')
    d['n']=f.size()
    idx=['gene']
    a,b=[d.xs(v,level='Up') for v in [True,False]]
    j=a.index.intersection(b.index)
    a,b=a.loc[j],b.loc[j]
    if len(index)>2:
        # Each side has equal total weight in every observed stratum.
        mass=np.minimum(a.n,b.n)
        wt=mass/mass.groupby(level='gene').transform('sum')
        def collapse(q):
            z=q[cols].mul(wt,axis=0).groupby(level='gene').sum()
            z['n']=mass.groupby(level='gene').sum()
            return z
        a,b=map(collapse,[a,b])
    ok=(a.n>=10)&(b.n>=10)
    return a[ok],b[ok]

def regional(d,ix):
    v={a:d[[a+str(i) for i in ix]+[a+str(i+4) for i in ix]].to_numpy() for a in 'MHT'}
    type_sum=v['M']+v['H']
    share=np.divide(v['H'],type_sum,out=np.full_like(type_sum,np.nan),where=type_sum>0)
    out={}
    for k,x in {**v,'S':type_sum,'F':100*share}.items():
        out['control_'+k]=x[:,:len(ix)].mean(1)
        out[k]=(x[:,len(ix):]-x[:,:len(ix)]).mean(1)
    # Exact two-term decomposition first within each pair.
    half=(share[:,:len(ix)]+share[:,len(ix):])/2
    out['amount']=((1-half)*(type_sum[:,len(ix):]-type_sum[:,:len(ix)])).mean(1)
    out['composition']=out['M']-out['amount']
    out['den']=d.n
    return pd.DataFrame(out,index=d.index)

def process(chrom):
    z=pd.read_parquet(DEST/f'{chrom}.parquet',use_threads=False)
    rows=[]
    specs={'all':z.Up.notna(),'body':z.dist>2000,'high_cov':z.min_depth>=5,'outside_ATAC':~z.active,
           'ATAC':z.active,'versus_below':z.Up|z.Invariant,'vs_unmarked':~(z.Invariant|z.Down)}
    for label,flag in specs.items():
        sub=z.loc[flag]
        cols=[f'{key}{i}' for key in 'MHT' for i in range(8,16)]
        a,b=group_averages(sub,['gene','Up'],cols)
        for arm,d in [('inside',a),('rest',b)]:
            out=regional(d,[8,9,10,11])
            for j in range(4):
                y=regional(d,[8+j])
                for term in ['M','H','T','F','amount','composition']:
                    out[term+str(j)]=y[term]
            rows.append(out.assign(test=label,arm=arm,fold='all',chrom=chrom).reset_index())
    for j in [0,1]:
        choose=[8+j,10+j]
        score=[9-j,11-j]
        cols=[f'{key}{i+q}' for key in 'MHT' for i in score for q in [0,4]]
        bins={'T':(z[['T'+str(k) for k in choose]].mean(1)//5).clip(upper=19).astype(int),
              'H':(z[['H'+str(k) for k in choose]].mean(1)//5).clip(upper=19).astype(int),
              'early':(z[['T'+str(k-8) for k in choose]].mean(1)//10).clip(upper=9).astype(int)}
        for k,b in bins.items():z['bin_'+k]=b
        for label,matched in [('unmatched',[]),('T',['T']),('TH',['T','H']),('THearly',['T','H','early'])]:
            a,b=group_averages(z,['gene','Up']+['bin_'+x for x in matched],cols)
            for arm,d in [('inside',a),('rest',b)]:
                out=regional(d,score)
                rows.append(out.assign(test=label,arm=arm,fold=str(2-j),chrom=chrom).reset_index())
    return pd.concat(rows,ignore_index=True)

def recur(c):
    subprocess.run([sys.executable,'-u',__file__,c],check=True)

def main():
    with ThreadPoolExecutor(4) as pool:list(pool.map(recur,AUTO))
    x=pd.concat([pd.read_parquet(DEST/f'{c}_out.parquet') for c in AUTO],ignore_index=True)
    assert not x.duplicated(['gene','test','arm','fold']).any()
    x.to_parquet(TAB/'paired_genes.parquet',index=False,compression='zstd')
    print(x.groupby(['test','arm','fold'])[['T','M','H','F','amount','composition','control_T','control_H']].mean().round(3).to_string())

if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    if len(sys.argv)==1:main()
    else:
        chrom=sys.argv[1]
        assign(chrom)
        process(chrom).to_parquet(DEST/f'{chrom}_out.parquet',index=False)
