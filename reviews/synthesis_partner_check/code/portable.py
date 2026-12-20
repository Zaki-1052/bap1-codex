# reviews/synthesis_partner_check/code/portable.py
"""Check the strong contact contrasts from the distributed coordinates and recomputed ranks."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, t
import hashlib

P=Path(__file__).resolve().parents[1]
R=P.parents[1]
SRC=R/'investigations/gene_contacts/results'
D=P/'results'


def tab(name):
    return pd.read_csv(D/name,sep='\t')


def gain(z,w):
    # Collapse tied observations at their pooled weighted median rank.
    ranks=[]
    for i in range(3):
        x=z[:,i]
        y=pd.Series(w).groupby(x).sum().sort_index()
        ranks.append((y.cumsum()-y/2).loc[x].to_numpy())
    c=np.cov(np.array(ranks),aweights=w)
    rho=c[0,1:]/np.sqrt(c[0,0]*np.diag(c)[1:])
    return rho[0]-rho[1]


def readout(g,k):
    # Adult indices and per-pool sex and batch assignment are tested separately.
    field=lambda key:g[[f'{key}{j}' for j in range(8,16)]].to_numpy(float)
    if k=='F':
        h=field('H')
        t0=h/(field('M')+h)*100
    else:t0=field(k)
    changes=t0[:,4:]-t0[:,:4]
    return .5*(changes[:,:2]+changes[:,2:])


def estimate(grid,triples):
    same,other=[triples[[f'P13_ctrl_M{i}_ice_area_{q}' for i in [1,2,3]]].astype(float).mean(axis=1)
                 for q in ['same','other']]
    sign=np.where(same>1.5*other,1,np.where(other>1.5*same,-1,0))
    d=triples.loc[sign!=0,['focal','partner','chrom','center','same','other']].copy()
    d['dir']=sign[sign!=0]
    d['gap']=abs(d.center-d.same)
    assert (d.same+d.other==2*d.center).all()
    genes=['focal','partner','gap']
    counts=d.groupby(genes+['dir']).size().unstack().dropna().reset_index()
    counts['size']=counts.groupby('focal').gap.transform('size')
    x=d.merge(counts,on=genes,validate='many_to_one')
    x['w']=1/(x['size']*np.where(x.dir==1,x[1],x[-1]))
    assert x.focal.nunique()==237
    assert x.loc[x.dir==1].shape[0]==8817 and x.loc[x.dir==-1].shape[0]==6457
    np.testing.assert_allclose(x.groupby(['focal','dir']).w.sum(),1.,atol=1e-12)
    key=grid.assign(num=np.arange(len(grid))).set_index(['chrom','start']).num
    coords=np.array([key.loc[list(zip(x.chrom,x[v]*5000))].to_numpy() for v in ['center','same','other']])
    assert np.array_equal(grid.gene.values[coords[0]],x.focal)
    assert np.array_equal(grid.gene.values[coords[1]],x.focal)
    assert np.array_equal(grid.gene.values[coords[2]],x.partner)
    out={}
    for chem in ['F','T']:
        y=readout(grid,chem)
        for code,label in [(1,'same'),(-1,'other')]:
            vals=[]
            for c in ['none']+['chr'+str(i) for i in range(1,20)]:
                keep=(x.dir.eq(code)&x.chrom.ne(c)).to_numpy()
                p,q,r=coords[:,keep]
                vals.append(np.mean([gain(np.column_stack([y[p,j],y[q,1-j],y[r,1-j]]),x.w.to_numpy()[keep])
                              for j in [0,1]]))
            out[chem,label]=np.array(vals)
        out[chem,'difference']=out[chem,'same']-out[chem,'other']
    source=tab('exact.tsv')
    for label in ['same','other','difference']:
        out['FminusT',label]=out['F',label]-out['T',label]
    for (chem,label),a in sorted(out.items()):
        s=source.query("selection=='strong' and matching=='lag' and target==@chem and favored==@label")
        h=t.ppf(.975,18)*np.sqrt(18.)*np.std(a[1:])
        np.testing.assert_allclose([a[0],a[0]-h,a[0]+h],s.iloc[0][['estimate','lower','upper']].values.astype(float),atol=1e-9)
        print(chem,label,'%.8f [%.8f, %.8f]'%(a[0],a[0]-h,a[0]+h))


def main():
    files={}
    for path in D.glob('*_inputs.tsv'):
        md=tab(path.name)
        for r in md[md.root=='research'].itertuples():
            if r.path in files:
                assert r.sha256==files[r.path]
                continue
            with open(R/r.path,'rb') as f:
                files[r.path]=hashlib.file_digest(f,'sha256').hexdigest()
                assert files[r.path]==r.sha256,r.path
    print('Local inputs checked',len(files))
    lib=pd.read_csv(R/'investigations/acquisition/results/libraries.tsv',sep='\t').iloc[8:]
    assert lib.sex.tolist()==['female']*2+['male']*2+['female']*2+['male']*2
    assert lib.condition.tolist()==['control']*4+['mutant']*4 and lib.batch.tolist()==[1,2]*4
    grid=pd.read_parquet(SRC/'grid.parquet')
    triples=pd.read_parquet(SRC/'triples.parquet')
    assert len(grid)==71200 and len(triples)==311244
    draw=tab('first_draw.tsv.gz')
    for _,t0 in draw.groupby(['group','condition']):
        assert len(np.unique(t0[['focal','partner']]))==2*len(t0)
    subs=tab('draws.tsv.gz')
    summary=tab('draw_summary.tsv')
    for _,x in summary.iterrows():
        t0=subs[subs.group.eq(x.group)&subs.condition.eq(x.condition)][x.metric]
        assert len(t0)==128 and x.draws==len(t0)
        np.testing.assert_allclose(t0.quantile([.05,.5,.95]),[x.p05,x['median'],x.p95],atol=1e-9)
    print('Disjoint arms and drawing estimates verified',len(summary))
    estimate(grid,triples)
    print('All nine main exact intervals recovered.')


if __name__=='__main__':main()
