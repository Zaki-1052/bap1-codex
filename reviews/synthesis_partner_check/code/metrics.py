# reviews/synthesis_partner_check/code/metrics.py
"""Independent implementation of the distributions and matched-dependence checks."""
from common import *
from scipy.stats import rankdata,spearmanr

TERMS=['F','T','H','M','S','logitF']
CROSS=['1_2','2_1']
DESIGN=['population','assay','selection','condition','target','split']

def changes(d,prefix=''):
    lib=table(R/'investigations/acquisition/results/libraries.tsv')
    lib=lib[lib.stage.eq('adult')]
    cols=lambda letter:[prefix+letter+str(j) for j in lib.offset]
    x={letter:d[cols(letter)].to_numpy('f8') for letter in 'MHT'}
    assert np.all(np.abs(x['H']+x['M']-x['T'])<100)
    x['S']=x['H']+x['M']
    x['F']=np.divide(x['H']*100,x['S'],out=np.full_like(x['S'],np.nan),where=x['S']>0)
    x['logitF']=np.log((x['H']+.25)/(x['M']+.25))
    diff=[]
    for batch in [1,2]:
        kept=lib[lib.batch==batch]
        pair=[]
        for sex in ('male','female'):
            idx=kept.loc[kept.sex.eq(sex)].set_index('condition').offset
            pair.append([(x[k][:,idx.mutant-8]-x[k][:,idx.control-8]) for k in TERMS])
        diff.append(np.mean(pair,axis=0))
    return np.stack(diff,axis=0).transpose(2,1,0),x['S'].min(1)

def setup(label):
    if label=='grid':
        t0=table(CONT/'triples.parquet')
        g=table(CONT/'grid.parquet')
        d=table(OUT/'depth.tsv.gz')
        assert np.array_equal(g[['chrom','start','n']],d[['chrom','start','n']])
        full,m=changes(g)
        k=(g.chrom.str.slice(3).astype(int)*100000+g.start//5000).values
        assert len(np.unique(k))==len(k)
        lookup=np.full(2_000_000,-1,int)
        lookup[k]=np.arange(len(k))
        j=t0.chrom.str.slice(3).astype(int).to_numpy()
        pos=lookup[(j[:,None]*100000+t0[['center','same','other']].to_numpy())]
        assert np.all(pos>=0)
        t0['min_cg']=g.n.to_numpy()[pos].min(axis=1)
        t0['max_cg']=g.n.to_numpy()[pos].max(axis=1)
        t0['min_modified']=m[pos].min(axis=1)
        t0['min_dep']=d.effective_minimum.to_numpy()[pos].min(axis=1)
        t0['steps']=abs(t0.other-t0.center)
        v=full[pos]
        assert np.all(np.isfinite(v))
    else:
        t0=table(CONT/'peak_contacts.parquet')
        v=np.stack([changes(t0,s+'_')[0] for s in ['anchor','same','other']],axis=1)
        ok=np.isfinite(v).all(axis=(1,2,3))
        assert ok.sum()==633
        t0,v=t0.loc[ok].copy().reset_index(drop=True),v[ok]
    t0['chrom_id']=t0.chrom.str.slice(3).astype(int)
    return t0,v

def side(d,method='ice_area',age='P13'):
    return [d[[f'{lib}_{method}_{a}' for lib in LIBS if lib.startswith(age)]].to_numpy('f8').mean(axis=1)
            for a in ('same','other')]

def screen(x,y,h=1.):
    z=np.divide(x-y,x+y,out=np.zeros_like(x),where=x+y>0)
    take=z>((h-1)/(h+1))
    diff=take!=(x>h*y)
    if diff.any():
        np.testing.assert_allclose(x[diff],h*y[diff],atol=1e-14,rtol=1e-14)
        print("Rounded threshold ties",h,int(diff.sum()),flush=True)
    return take

def wrank(a,w):
    # Sort first and group ties as equal mass. This implementation does not use np.unique.
    order=np.argsort(a,kind='stable')
    values=a[order]
    weight=w[order]
    first=np.r_[0,np.flatnonzero(values[1:]!=values[:-1])+1]
    mass=np.add.reduceat(weight,first)
    mid=np.cumsum(mass)-mass/2
    ans=np.empty(len(w))
    ans[order]=np.repeat(mid,np.diff(np.r_[first,len(order)]))
    return ans/mass.sum()

def triple(v,split,term):
    y=v[:,:,TERMS.index(term),:]
    return np.column_stack([y[:,0,split],y[:,1:,1-split]])

def frequency(a):
    n=pd.Series(a)
    return 1/n.groupby(n).transform('size').values

def variable(y,w):
    ranks=np.array([wrank(a,w) for a in y.T])
    return np.vstack([ranks,y.T])

def score(features,w):
    m=np.average(features,weights=w,axis=1)
    resid=features-m[:,None]
    cov=(resid*w)@resid.T/w.sum()
    sd=np.sqrt(cov.diagonal())
    corr=cov/np.outer(sd,sd)
    x,y,z=features[3:]
    a,b=np.abs(x-y),np.abs(x-z)
    gap=corr[0,1]-corr[0,2]
    g0=np.average(a,weights=w)
    g1=np.average(b,weights=w)
    near=np.average((a<b)+.5*(a==b),weights=w)
    return dict(rho_same=corr[0,1],rho_other=corr[0,2],rho_gap=gap,closer=near,error_same=g0,error_other=g1,
                error_gap=g1-g0,scaled_cov=(cov[3,4]-cov[3,5])/(sd[3]*np.sqrt(np.mean(sd[4:]**2))),
                sd_same=sd[4],sd_other=sd[5],r_same=corr[3,4],r_other=corr[3,5],r_gap=corr[3,4]-corr[3,5])

def direct(y,w):
    return score(variable(y,w),w)

def averaged(v,w,term):
    ab=[direct(triple(v,j,term),w) for j in [0,1]]
    return pd.DataFrame(ab).mean().to_dict()

def validate(label,t0,v):
    expected=table(CONT/'estimates.tsv.gz')
    p=expected[expected.population.eq(label)].set_index(DESIGN)
    results=[]
    for assay in ['ice_area','raw_area','ice_one','raw_one']:
        for age in ['P13','adult']:
            comp=side(t0,assay,age)
            for i,arm in enumerate(['same','other']):
                for f in [1.,1.5,2.]:
                    selected=screen(comp[i],comp[1-i],f)
                    flags=[(age,f'{arm}_{f:g}',selected)]
                    if i==0 and f==1. and age=='P13':
                        flags.append(('all','all',np.ones(len(t0),bool)))
                    if f==1. and assay=='ice_area':
                        x=[t0[[f'{lib}_{assay}_{a}' for lib in LIBS if lib.startswith(age)]].values
                           for a in ['same','other']]
                        flags.append((age,arm+'_3of3',(x[i]>x[1-i]).all(axis=1)))
                        other=side(t0,assay,dict(P13='adult',adult='P13')[age])
                        flags.append((age,arm+'_repeat',selected&(other[i]>other[1-i])))
                        if label=='grid':
                            flags.extend([(age,arm+'_long',selected&(t0.steps>=20)),(age,arm+'_inside15',selected&t0.inside15)])
                    for stamp,k,s in flags:
                        for term in TERMS[:4]:
                            row=(label,assay,stamp,k,term)
                            if (*row,'mean') not in p.index:continue
                            w=frequency(t0.focal.values[s])
                            all_est=[]
                            for b,split in enumerate(CROSS):
                                y=triple(v[s],b,term)
                                z=direct(y,w)
                                all_est.append(z)
                            all_est.append(pd.DataFrame(all_est).mean().to_dict())
                            for split,estimate in zip(CROSS+['mean'],all_est,strict=True):
                                ref=p.loc[(*row,split)]
                                assert ref.triples==s.sum() and ref.genes==round(w.sum()),(*row,split,ref.triples,int(s.sum()))
                                delta=max(abs(ref[a]-b) for a,b in estimate.items())
                                assert delta<.0000001,(*row,split,delta)
                                results.append(dict(zip(DESIGN,(*row,split)),rows=len(w),genes=ref.genes,error=delta,**estimate))
    out=pd.DataFrame(results)
    assert not out.duplicated(DESIGN).any()
    print('Verified',label,len(out),'rows. Max absolute error',out.error.max(),flush=True)
    return out

def main():
    both=[]
    for label in ['peak','grid']:
        tab,v=setup(label)
        both.append(validate(label,tab,v))
    write(pd.concat(both),'recovered.tsv.gz')
    report('recovered')

if __name__=='__main__':
    main()
