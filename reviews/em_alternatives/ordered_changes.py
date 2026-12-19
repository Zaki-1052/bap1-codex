# reviews/em_alternatives/ordered_changes.py
"""Rotate the two observed changes together into the discovery order."""
from study import np, OUT, read, Study, Table, strata, blocks
from order import discover,columns


def main():
    s=Study()
    prior=read(OUT/'ordering_screens.tsv.gz',dtype={'screen':str})
    out=Table('ordered_changes',['discovery','minimum_pp'])
    for pair,j,opp,screen in strata():
        i=np.flatnonzero(s.group(screen,'gain')&(s.nmin>=3))
        y=columns(100*s.p[:,[j,j+4]],i,i,'changes')
        for mode in ['other_three','opposite_batch']:
            d=columns(discover(s,j,mode),i,i,'changes')
            for cut in [0,5,10,15]:
                row=prior[(prior.group=='gain')&(prior.test=='changes')&(prior.pair==pair)&
                    (prior.screen==screen)&(prior.discovery==mode)&(prior.minimum_pp==cut)]
                assert len(row)==1
                use=(d.round(9).prod(1)<0)&(abs(d).min(1).round(9)>=cut)
                take=np.flatnonzero(use)
                side=(d[take,0]<0).astype(int)
                a,b=[d[take,k] for k in (side,1-side)]
                x,z=[y[take,k] for k in (side,1-side)]
                assert min(a)>0 and max(b)<0 and row.selected.item()==len(take)
                pieces=blocks(s.chrom[i[take]],n=np.ones(len(take)),higher=x,lower=z,
                     product=x*z,mean=(x+z)*.5,gap=x-z,disc_higher=a,disc_lower=b)
                ans={k:v/pieces['n'] for k,v in pieces.items() if k!='n'}
                np.testing.assert_allclose(ans['product'][0],row['product'].item(),atol=1.e-8)
                out.add((mode,cut),pair,screen,ans,eligible=len(i),selected=len(take),
                        discovery_higher_is_forward=(side==0).sum())
    x=out.finish()
    print(x[x.minimum_pp==10].round(3).to_string(index=False))


if __name__=='__main__':main()
