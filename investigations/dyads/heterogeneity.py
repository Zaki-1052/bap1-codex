# investigations/dyads/heterogeneity.py
"""Do control hydroxymethylation-rich positions preferentially gain total modified CG?"""
from contrasts import *

PREP=['batch','sex','diagonal','all','drop_F1','drop_F2','drop_M1','drop_M2']
GROUP=['genes','grid','P20_Q1','P20_Q5','atac_gain','atac_loss','atac_other','ub_gain','ub_other','ub_loss',
       'ring_gain','ring_loss','ac_loss','ac_gain','me3_gain','me3_loss','frank_Late','frank_Early','frank_Both']
METRIC=['A','B','ctrl_A','mut_A','ctrl_B','mut_B']


def pairs(s,h,split):
    """Means and bilinear estimates using distinct pools. S and H are fractions here."""
    if split in PREP[:3]:
        a,b={'batch':([0,2],[1,3]),'sex':([0,1],[2,3]),'diagonal':([0,3],[1,2])}[split]
        sx,sy=s[:,a].mean(1),s[:,b].mean(1)
        hx,hy=h[:,a].mean(1),h[:,b].mean(1)
        ss=sx*sy;hs=(hx*sy+hy*sx)/2
        m=(sx+sy)/2;v=(hx+hy)/2
    else:
        keep=np.arange(4) if split=='all' else np.delete(np.arange(4),PREP.index(split)-4)
        x=s[:,keep]
        y=h[:,keep]
        n=len(keep)
        m=x.mean(axis=1);v=y.mean(axis=1)
        ss=(n*m*m-(x*x).mean(axis=1))/(n-1)
        hs=(n*m*v-(x*y).mean(axis=1))/(n-1)
    return m,v,1-m,ss,hs,m-ss,v-hs


def terms(y,split):
    s=y.sum(axis=-1)
    h=y[:,:,1]
    c,hc,uc,cc,ch,cu,chu=pairs(s[:,:4],h[:,:4],split)
    m,hm,um,mm,mh,mu,mhu=pairs(s[:,4:],h[:,4:],split)
    # A=s_mut*u_ctrl and B=s_ctrl*u_mut, representing two possible pairings
    # of states at independent draws of the two genotypes. Additional factors
    # avoid division by noisy individual-site sums, and define the estimand.
    # A zero placeholder is never reported where a term would need a denominator.
    zeros=np.zeros(len(y))
    result={
        'plain':[uc*m,c*um,zeros,uc*hm,hc*um,zeros],
        'ctrl':[cu*m,cc*um,chu*m,cu*hm,ch*um,zeros],
        'mut':[uc*mm,c*mu,zeros,uc*mh,hc*mu,c*mhu],
        'both':[cu*mm,cc*mu,chu*mm,cu*mh,ch*mu,cc*mhu]}
    return np.stack([a for row in result.values() for a in row],axis=1)


def explicit(y):
    # Average over every ordered assignment of different control and mutant pools.
    from itertools import permutations
    answers=[]
    for (i,j),(k,l) in product(permutations(range(4),2),repeat=2):
        c0,c1,m0,m1=y[:,i],y[:,j],y[:,4+k],y[:,4+l]
        uc=1-c0.sum(1); um=1-m0.sum(1)
        a=m0.sum(1)*uc; b=c0.sum(1)*um
        w0=c1.sum(1);w1=m1.sum(1);h0=c1[:,1];h1=m1[:,1]
        z=np.zeros(len(y))
        r=[[a,b,z,m0[:,1]*uc,c0[:,1]*um,z],
           [w0*a,w0*b,h0*a,w0*m0[:,1]*uc,h0*b,z],
           [w1*a,w1*b,z,h1*a,w1*c0[:,1]*um,h1*b],
           [w0*w1*a,w0*w1*b,h0*w1*a,h1*w0*a,h0*w1*b,h1*w0*b]]
        answers.append(np.stack([u for t in r for u in t],axis=1))
    return np.mean(answers,axis=0)


def regions(chrom,groups,pos):
    output=[]
    for name,p in groups:
        if name not in GROUP:continue
        t=p[p.chrom.eq(chrom)]
        for zone in (['body'] if 'ncg' in t else ['core','flank']):
            r,k,n=positions(pos,t,zone)
            w=1./n[r]
            assert np.isclose(w.sum(),np.sum(n>0))
            output.append((name,zone,k,w,n))
    return output


def stats(d):
    res={}
    a=d[...,0];b=d[...,1]
    assert np.min([a,b])>0
    v={'log_SU':np.log2(a/b)}
    ca,ma=100*d[...,2]/a,100*d[...,3]/a
    cb,mb=100*d[...,4]/b,100*d[...,5]/b
    v.update(mut_A=ma,ctrl_B=cb,net=ma-cb)
    if (ca>0).all():v.update(ctrl_A=ca,start_bias=ca-cb,share_A=ma-ca)
    if (mb>0).all():v.update(mut_B=mb,end_bias=ma-mb,share_B=mb-cb)
    if 'start_bias' in v and 'end_bias' in v:
        v['location']=(v['start_bias']+v['end_bias'])/2
        v['within']=(v['share_A']+v['share_B'])/2
        np.testing.assert_allclose(v['location']+v['within'],v['net'],atol=1.e-7)
    return v


def summarize(t):
    rows=[]
    for key,a in t.groupby(['panel','window','weight']):
        h=dict(zip(['panel','window','weight'],key))
        v=a.set_index(['chrom','split']).loc[pd.MultiIndex.from_product([AUTO,PREP])]
        x=v[METRIC].to_numpy().reshape(19,len(PREP),6)
        z=omit(x)   # aggregate numerator and denominator, then calculate each ratio
        stat=stats(z)
        n=int(a[a.split.eq('all')].n.sum())
        for label,b in stat.items():
            info=interval(b[:,3])
            p=b[0,4:]
            # 4 sex × adult prep strata. Omit the mutant and control together.
            e=student.ppf(.975,3)*np.sqrt(.75*np.sum((p-p.mean())**2))
            rows.append({**h,'n':n,'metric':label,**info,'batch':b[0,0],'sex':b[0,1],'mixed':b[0,2],
                         'lib_lo':info['value']-e,'lib_hi':info['value']+e,'omit_stratum_min':p.min(),'omit_stratum_max':p.max()})
    m=pd.DataFrame(rows)
    write(m,TAB/'composition_location.tsv',float_format='%.10g')
    keep=m[m.panel.isin(['genes','grid','atac_loss','atac_gain','ub_gain','ring_gain','frank_Late'])]
    print(keep.pivot(index=['panel','window','weight'],columns='metric',values='value').round(3).to_string())


def main():
    p=ArgumentParser()
    p.add_argument('--summary',action='store_true')
    a=p.parse_args()
    target=TAB/'composition_moments.tsv.gz'
    if not a.summary:
        groups=list(panels())
        rows=[]
        for c in AUTO:
            pos,m=grid(c,'fractions')
            x=m[:,16:].reshape(-1,8,2)/100
            # The mean over all three partitions equals the distinct-pool product
            # for a bilinear term, but products of two bilinear terms may differ.
            check=x[::2000]
            np.testing.assert_allclose(terms(check,'all'),explicit(check),atol=1.e-10,rtol=1.e-9)
            subsets=regions(c,groups,pos)
            for split in PREP:
                y=terms(x,split)
                for panel,window,k,w,n in subsets:
                    v=w@y[k]
                    for j,weight in enumerate(['plain','ctrl','mut','both']):
                        u=v[(6*j):(6*j+6)]
                        rows.append(dict(chrom=c,panel=panel,window=window,weight=weight,split=split,
                                         n=(n>0).sum(),sites=n.sum(),**dict(zip(METRIC,u))))
                del y
            print(c,len(rows),flush=True)
        write(pd.DataFrame(rows),target,float_format='%.14g')
    summarize(read(target))


if __name__=='__main__':main()
