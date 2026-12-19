# reviews/em_alternatives/recovery.py
"""Single-channel state-specific read recovery and orientation odds."""
from study import np, Study, Table, strata, blocks


def weighted(p,a,b):
    """p is [baseline affected side, baseline partner, test affected side, test partner].
    A and B are competing products of relative depth between strands and genotypes.
    """
    c,v,g,h=p.T
    s=c*(1-v)*h
    t=(1-c)*v*(1-h)
    total=s+t
    # Under invariant true orientation odds and before the putative loss,
    # the expected modified fraction on the affected side is s/(s+t).
    return dict(norm=b*total,increment=(a-b)*total,obs=b*(g*total-s),
                pred_altered_modified=(a-b)*(1-g)*total,
                pred_altered_unmodified=-(a-b)*g*total,
                mod_num=a*g*total,mod_den=b*s,unmod_num=a*(1-g)*total,unmod_den=b*t)


def test_algebra():
    rng=np.random.default_rng(43812)
    p=rng.uniform(.05,.95,(500,2))
    odds=p/(1-p)
    z=odds*rng.uniform(.25,2,(500,1))
    true=z/(1+z)
    b=rng.uniform(.3,3.,500)
    for which in ['modified','unmodified']:
        rate=rng.uniform(.4,1.6,500)
        m,u=(rate,1.) if which=='modified' else (1.,rate)
        factor=true[:,0]*m+(1-true[:,0])*u
        observed=np.column_stack([p,true[:,0]*m/factor,true[:,1]])
        res=weighted(observed,factor*b,b)
        np.testing.assert_allclose(res['obs'],res['pred_altered_'+which],atol=1.e-12)
        np.testing.assert_allclose(res['mod_num'],m*res['mod_den'],atol=1.e-12)
        np.testing.assert_allclose(res['unmod_num'],u*res['unmod_den'],atol=1.e-12)
    print('Recovered single-state predictions under either known perturbation for 500 synthetic sites.')


def summarize(chrom,w):
    a=blocks(chrom,**w,norm_sq=w['norm']**2)
    assert min(a['mod_den'].min(),a['unmod_den'].min())>0
    z={k:100*a[k]/a['norm'] for k in ['obs','pred_altered_modified','pred_altered_unmodified']}
    z['residual_modified']=z['obs']-z['pred_altered_modified']
    z['residual_unmodified']=z['obs']-z['pred_altered_unmodified']
    z['required_mod_factor']=a['mod_num']/a['mod_den']
    z['required_unmod_factor']=a['unmod_num']/a['unmod_den']
    z['weighted_depth_shift']=100*a['increment']/a['norm']
    z['effective_n']=a['norm']**2/a['norm_sq']
    np.testing.assert_allclose(z['weighted_depth_shift'],z['pred_altered_modified']-z['pred_altered_unmodified'],atol=1.e-9)
    return z


def main():
    test_algebra()
    s=Study()
    out=Table('recovery',['orientation','affected','sample','support'])
    for pair,j,opp,screen in strata():
        # Reference estimate of local coverage uses the other sex. The
        # floor limits sensitivity to very small opposite-sex denominators.
        ext=s.n[:,[opp,opp+4]]
        proxy=(ext/np.median(ext,axis=(0,2))[None,:,None]).mean((1,2))
        weight=np.maximum(.75,proxy)
        normal=((proxy>=.5)&(proxy<=2.)&(ext.min((1,2))>=3))
        for cue,score in [('strong_A',s.a),('shift_A',s.shift)]:
            group=(np.abs(score)>=2)&s.group(screen,'gain')
            for name,mask,k in [('all3',s.nmin>=3,0),
                                ('all1',s.nmin>=1,0),
                                ('excluded',(~np.isin(s.chrom,[6,8,14]))&(s.nmin>=3),0),
                                ('poisson_other',normal,1),
                                ('poisson_all',np.ones_like(group),1)]:
                if cue=='shift_A' and name!='all3':continue
                ix=np.flatnonzero(group&mask)
                # In the Poisson version the four-depth product forces both
                # contributions to exactly zero whenever a depth is missing.
                ok=s.n[ix][:,[j,j+4]].min((1,2))>0
                i=ix[ok]
                assert k or ok.all()
                for sample,which in [('mutant',(j,j+4)),('control',(j+4,j))]:
                    for label,m in [('favored',1),('other',-1)]:
                        side=(m*score[i]<0).astype(int)
                        def oriented(arr):
                            return np.column_stack([arr[i,g,orient] for g in which for orient in [side,1-side]])
                        depth=oriented(s.n).astype(float)
                        p=oriented(s.p)
                        c,v,g,h=depth.T
                        # Independent Poisson factorial moments. Multiply both
                        # depth products by the same four-depth weight. Every
                        # repeated depth uses n(n-1). This includes zero rows
                        # without assigning any missing methylation fraction.
                        common=depth.prod(1)/weight[i]**6 if k else 1.
                        a=common*(v-k)*(g-k)
                        b=common*(c-k)*(h-k)
                        w=weighted(p,a,b)
                        stats=summarize(s.chrom[i],w)
                        out.add((cue,label,sample,name),pair,screen,stats,eligible=len(ix),
                                observed=len(i),windows=len(np.unique(s.window[ix])),
                                largest_weight=w['norm'].max()/w['norm'].sum())
        print('Compared',pair,screen)
    x=out.finish()
    print(x.query("orientation=='strong_A' and affected=='favored' and sample=='mutant'").round(4).to_string(index=False))
    print(x.query("support=='all3' and metric in ['obs','residual_modified','residual_unmodified']").round(4).to_string(index=False))


if __name__=='__main__':main()
