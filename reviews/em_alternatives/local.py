# reviews/em_alternatives/local.py
"""Can a shared local shift toward fully modified/unmodified states explain gap contraction?"""
from study import np, Study, Table, blocks, strata, verify


def neighboring(s,choice):
    """Adjacent sampled sites after screening, before filtering on measured coverage."""
    ix=np.flatnonzero(choice)
    same=s.window[ix[:-1]]==s.window[ix[1:]]
    a,b=ix[:-1][same],ix[1:][same]
    return np.r_[a,b],np.r_[b,a]


def contrast(chrom,d,e,b,h,sgn,sgb):
    """d,e are anchor gaps. b,h are between-CpG mean contrasts. Control then mutant.

    Products e*b and d*h each use different genotype samples. Their difference
    has zero expectation under common affine rescaling of both sites even if
    technical errors for two nearby loci in the same library are correlated.
    """
    d=d*sgn
    e=e*sgn
    b=b*sgb
    h=h*sgb
    out=blocks(chrom,n=np.ones(len(chrom)),gap_C=d,gap_M=e,neighbor_C=b,neighbor_M=h,
               Mc_times_Cn=e*b,Cc_times_Mn=d*h,residual=e*b-d*h)
    m={k:v/out['n'] for k,v in out.items() if k!='n'}
    m['gap_ratio']=m['gap_M']/m['gap_C']
    m['neighbor_ratio']=m['neighbor_M']/m['neighbor_C']
    m['ratio_of_products']=m['Mc_times_Cn']/m['Cc_times_Mn']
    return m


def check():
    rng=np.random.default_rng(44795)
    chrom=np.repeat(np.arange(1,20),100)
    p=rng.uniform(.05,.95,size=(len(chrom),2,2))
    a=rng.dirichlet([2,3,4],size=len(chrom))
    # Arbitrary, different transformation for each pair of matched loci.
    z=p*a[:,0,None,None]+a[:,1,None,None]
    d,e=[q[:,0,0]-q[:,0,1] for q in (p,z)]
    b,h=[q[:,0].mean(1)-q[:,1].mean(1) for q in (p,z)]
    ans=contrast(chrom,d,e,b,h,np.sign(d),np.sign(b))
    np.testing.assert_allclose(ans['residual'],0.,atol=1.e-13)
    np.testing.assert_allclose(ans['ratio_of_products'],1.)
    ans=contrast(chrom,.8*d,.4*d,b,h*0+b,np.sign(d),np.sign(b))
    np.testing.assert_allclose(ans['ratio_of_products'],.5)
    print('Checked zero and half-scale values using synthetic heterogeneous local fractions.')


def main():
    check()
    s=Study()
    verify(s)
    table=Table('local',['group','minimum','separation','orientation'])
    for pair,j,opp,screen in strata():
        for group in ['gain','loss']:
            l,r=neighboring(s,s.group(screen,group))
            delta=np.abs(s.pos[r]-s.pos[l])
            assert delta.min()>=2 and delta.max()<500
            dist={'all':np.ones_like(delta,bool),'2_10':delta<=10,'11_30':(delta>10)&(delta<=30),
                  '31_100':(delta>30)&(delta<=100),'101_499':delta>100}
            for limit in [1,3,5]:
                for label,flag in dist.items():
                    if (group!='gain' or limit!=3) and label!='all':continue
                    keep=flag&(s.nmin[l]>=limit)&(s.nmin[r]>=limit)
                    i,k=l[keep],r[keep]
                    # Each eligible pair contributes once in both directions. One
                    # strong-A endpoint suffices for that directed observation.
                    def gap(sample):
                        return (s.p[i,sample,0]-s.p[i,sample,1])*100
                    def between(sample):
                        return (s.p[i,sample].mean(1)-s.p[k,sample].mean(1))*100
                    d,e,b,h=gap(j),gap(j+4),between(j),between(j+4)
                    alt_gap,alt_b=gap(opp),between(opp)
                    # Ties in the other control are omitted and recorded.
                    orientations={'other_sex':np.sign(alt_gap.round(9))}
                    if group=='gain' and label=='all':
                        orientations['sequence']=np.sign(s.a[i])*(abs(s.a[i])>=2)
                    for key,g in orientations.items():
                        q=np.sign(alt_b.round(9))
                        take=(g*q)!=0
                        assert (s.window[i]==s.window[k]).all() and take.sum()>100
                        stats=contrast(s.chrom[i[take]],*[v[take] for v in (d,e,b,h,g,q)])
                        table.add((group,limit,label,key),pair,screen,stats,
                            adjacent_pairs=int(len(delta)//2),after_depth=int(keep.sum()//2),
                            directions=int(take.sum()),anchors=len(np.unique(i[take])),
                            distinct_pairs=len(np.unique(np.minimum(i[take],k[take]))),
                            windows=len(np.unique(s.window[i[take]])))
        print('Compared',pair,screen)
    x=table.finish()
    print(x.query("minimum==3 and metric in ['residual','gap_ratio','neighbor_ratio','ratio_of_products']").round(4).to_string(index=False))


if __name__=='__main__':main()
