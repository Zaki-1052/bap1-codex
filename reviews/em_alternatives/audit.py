# reviews/em_alternatives/audit.py
"""A separate read of the archive, main summaries, heterogeneous control identity and dispersion check."""
from zipfile import ZipFile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from common import R,read,write,hash_file

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
EM=R/'investigations/em_strands'
D=R/'investigations/direction'


def load():
    t=pd.read_parquet(D/'results/em_panel.parquet',use_threads=False)
    p={}
    noise={}
    counts={}
    export=read(EM/'results/export.tsv')
    with ZipFile(EM/'input/cg_strands.zip') as z:
        for lib in export['sample'].unique():
            raw=np.frombuffer(z.read(lib+'.bin'),'<u2').astype('int64').reshape(-1,2,3)
            n=raw[:,:,0]+65536*raw[:,:,1]
            m=np.rint(raw[:,:,2]*n/10000).astype(int)
            np.testing.assert_array_equal(n.sum(0),export.loc[export['sample']==lib,'total_calls'])
            p[lib]=np.divide(m,n,out=np.full(m.shape,np.nan),where=n>0)
            noise[lib]=np.divide(p[lib]*(1-p[lib]),n-1,out=np.full(m.shape,np.nan),where=n>=2)
            counts[lib]=(m,n)
    t['depth']=np.stack([v[1] for v in counts.values()]).min(axis=(0,2))
    # Determine strong-A sites directly from the saved normalized orientation lookup.
    from paired import pref
    _,_,scores,_=pref.load()
    a=scores[-2,t.code.to_numpy(),0]-scores[-1,t.code.to_numpy(),0]
    return t,p,noise,counts,a


def local(t,p,pair,opp,screen,expected):
    good=t[t['tail']&t['gain'+screen]]
    # Grouped lead() in each original window. Check support before orienting.
    nxt=good.reset_index().groupby(['chrom','start'])['index'].shift(-1)
    ok=nxt.notna()
    left,right=good.index.to_numpy()[ok],nxt[ok].to_numpy(dtype=int)
    d=t.depth.to_numpy()
    keep=(d[left]>=3)&(d[right]>=3)
    i=np.concatenate([left[keep],right[keep]])
    k=np.concatenate([right[keep],left[keep]])
    def two(y):
        return y[i,0]-y[i,1],(y[i].sum(1)-y[k].sum(1))/2
    sg,sb=two(p['ctrl_'+opp])
    use=(abs(sg)>5.e-12)&(abs(sb)>5.e-12)
    g,b=two(p['ctrl_'+pair])
    h,c=two(p['mut_'+pair])
    scale=np.sign(sg[use]*sb[use])
    m=(1.e4*scale*(h[use]*b[use]-g[use]*c[use])).mean()
    assert len(left)==expected.adjacent_pairs and use.sum()==expected.directions
    assert len(np.unique(np.minimum(i[use],k[use])))==expected.distinct_pairs
    np.testing.assert_allclose(m,expected.residual,atol=1.e-8)


def latent(t,p,noise,pair,screen,expected):
    keep=t['tail']&t['gain'+screen]&(t.depth>=3)
    a,b=p['ctrl_'+pair][keep].T
    x,y=p['mut_'+pair][keep].T
    va,vb=noise['ctrl_'+pair][keep].T
    dc=a-b
    dm=x-y
    gc=a+b-2*a*b
    gm=x+y-2*x*y
    # Correct the plug-in squared gap and the gap x discordance terms
    # directly by the observed marginal variance estimators.
    d2=dc**2-va-vb
    dgc=dc*gc-va*(1-2*b)+vb*(1-2*a)
    k=.5*(d2*gm-dm*dgc)
    np.testing.assert_allclose([1.e4*k.sum()/d2.sum(),2*k.sum()/(d2@gm)],
                [expected.covariance_floor_pp2,expected.fraction_floor],atol=1.e-8)


def hazard(t,a,counts,pair,screen,expected):
    # SciPy probabilities at each observed n,y combination and the saved
    # envelope coefficients, independent of links.sample_prob.
    c=read(OUT/'hazard_coefficients.tsv')
    c=c[c.d==8]
    ab=[]
    keep=(t['tail']&t['gain'+screen]&(abs(a)>=2)).to_numpy()
    for key in ['ctrl_'+pair,'mut_'+pair]:
        m,n=counts[key]
        keep&=n.min(1)>=8
    i=np.flatnonzero(keep)
    assert len(i)==expected.sites
    for key in ['ctrl_'+pair,'mut_'+pair]:
        m,n=counts[key]
        for side in [(a[i]<0).astype(int),(a[i]>0).astype(int)]:
            observations=np.column_stack([n[i,side],m[i,side]])
            unique,idx=np.unique(observations,axis=0,return_inverse=True)
            h=hypergeom.pmf(np.arange(9)[None,:],unique[:,0,None],unique[:,1,None],8)
            ab.append((h@c[['weighted_hazard','weight']].to_numpy())[idx])
    z=np.stack(ab,axis=1)
    pos=z[:,2,0]*z[:,1,0]*z[:,3,1]*z[:,0,1]
    neg=z[:,3,0]*z[:,0,0]*z[:,2,1]*z[:,1,1]
    np.testing.assert_allclose(np.log2(pos.sum()/neg.sum()),expected.log2_cross,atol=1.e-8)


def dispersion(t,a,p,noise):
    rows=[]
    for batch in [1,2]:
        for h in [1,2]:
            screen=str(h)+str(3-batch)
            for label,scope in [('gain',t['tail']&t['gain'+screen]),
                                ('strong_A',t['tail']&t['gain'+screen]&(abs(a)>=2)),
                                ('loss',t['tail']&t['loss'+screen]),
                                ('stable',t.background&t['stable'+screen])]:
                use=scope&(t.depth>=3)
                for g in ['ctrl','mut','change']:
                    def arm(sex):
                        c,m=[s+'_'+sex+str(batch) for s in ['ctrl','mut']]
                        x=p[m]-p[c] if g=='change' else p[g+'_'+sex+str(batch)]
                        v=noise[c]+noise[m] if g=='change' else noise[g+'_'+sex+str(batch)]
                        return x[use],v[use]
                    x,v=arm('M')
                    y,w=arm('F')
                    for k,weights in {'gap':[1.,-1.],'mean':[.5,.5]}.items():
                        raw=np.mean(((x-y)@weights)**2)
                        nominal=np.mean((v+w)@np.square(weights))
                        rows.append(dict(group=label,batch=batch,screen=screen,genotype=g,contrast=k,sites=int(use.sum()),
                             observed=1.e4*raw,binomial=1.e4*nominal,residual=1.e4*(raw-nominal),
                             ratio=raw/nominal))
    frame=pd.DataFrame(rows)
    write(frame,OUT/'dispersion.tsv',float_format='%.12g')
    print(frame[frame.contrast=='gap'].groupby(['group','batch','genotype'])[['observed','binomial','residual','ratio']].mean().round(4).to_string())


def main():
    # paired imports from the direction folder via primary, which also sets
    # its own study path. All data reads here use the archive directly.
    import primary
    print('Archive',hash_file(EM/'input/cg_strands.zip'))
    t,p,noise,counts,a=load()
    variants=[
        (local,'local',"group=='gain' and orientation=='other_sex' and minimum==3 and separation=='all'"),
        (latent,'latent',"group=='gain' and method=='same' and minimum==3"),
        (hazard,'hazard',"group=='gain' and orientation=='strong_A' and draws==8 and support=='pair'")]
    for fn,stem,test in variants:
        data=read(OUT/(stem+'_screens.tsv.gz'),dtype={'screen':str}).query(test)
        assert len(data)==8
        for row in data.itertuples():
            pair=row.pair
            opp=('M' if pair[0]=='F' else 'F')+pair[1]
            if fn is local:fn(t,p,pair,opp,row.screen,row)
            if fn is latent:fn(t,p,noise,pair,row.screen,row)
            if fn is hazard:fn(t,a,counts,pair,row.screen,row)
        print('Verified',stem,'all eight screens.')
    dispersion(t,a,p,noise)


if __name__=='__main__':main()
