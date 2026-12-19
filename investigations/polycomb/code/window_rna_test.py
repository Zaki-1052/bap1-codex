# investigations/polycomb/code/window_rna_test.py
"""Contrast nuclear RNA at the exact H3K36me2-selected summits and paired flanks."""
from window_rna import LIBS
from side_evidence import *
from age_scores import broader
from age_interaction import weights as timing_weights
import argparse

HELD=[2,4,5,6,9,11,12,13]
def counts():
    counts0=read(TAB/'window_rna_counts.tsv.gz')
    q=read(TAB/'window_rna_metadata.tsv').set_index('sample').loc[LIBS]
    assert q.stage.eq('adult').all()
    assert q.age_days.to_list()[:7]==q.age_days.to_list()[7:]
    assert q.sex.to_list()[:7]==q.sex.to_list()[7:]
    # Use the same sample depth as the 25 kb adult nuclear RNA analysis.
    f=1e6/q.effective.to_numpy()
    main=counts0[counts0.region.eq('local')].reset_index(drop=True)
    central=main[LIBS].to_numpy()*f
    d=read(TAB/'side_measures.tsv.gz')
    sides={}
    for k in ['inner','near','outer']:
        side=counts0[counts0.region.eq(k)]
        vals=[side[side.side.eq(s)].set_index('landmark').loc[d.landmark,LIBS].to_numpy()*f for s in ('left','right')]
        sides[k]=np.stack(vals,axis=1)
    return main,central,d,sides

def summaries(key,v,b,h,l,raw=None):
    rows=[];trace=[]
    for subset,j in [('all',np.arange(14)),('held',np.array(HELD))]:
        terms=effect(v[j],b[:,j])
        k=key['measure']
        def shift(x):
            c,m=np.split(x[j],2)
            return np.log2(m).mean()-np.log2(c).mean() if k=='ratio' else (m-c).mean()
        a=shift(h);z=shift(l)
        np.testing.assert_allclose(terms['estimate'],a-z,atol=1e-8)
        rows.append({**key,'libraries':subset,**terms,'upper_change':a,'lower_change':z})
    for k,s in enumerate(LIBS):
        trace.append({**key,'library':s,'upper':h[k],'lower':l[k],'contrast':v[k]})
    return rows,trace

def between(main,v):
    d=broader()
    assert d.landmark.equals(main.landmark)
    profiles=timing_weights(d)
    rows=[];samples=[]
    for (scope,rule),w in profiles.items():
        for measure in ['ratio','meanlog','pseudocount1','rank']:
            x=v;pc=.25;stat=measure
            if measure=='rank':x=st.rankdata(v,axis=0)/len(v);stat='difference'
            if measure=='pseudocount1':pc=1.;stat='meanlog'
            use=w.sum(axis=1)>0
            a,b=w[use].T
            fn=chromosome_draws(d.loc[use,'chrom'].to_numpy())
            y=x[use]
            contrast,draws=population_contrast(y,a,b,fn,stat,pc)
            if stat=='meanlog':y=np.log2(y+pc)
            key=dict(population=scope,rule=rule,measure=measure,n=use.sum(),positive_each=int((v[use]>0).all(axis=1).sum()))
            q,z=summaries(key,contrast,draws,a@y,b@y)
            rows.extend(q);samples.extend(z)
    out=pd.DataFrame(rows)
    write(out,TAB/'window_rna_between.tsv')
    write(pd.DataFrame(samples),TAB/'window_rna_between_libraries.tsv.gz')
    print(out.query("population=='primary' and rule in ['base','RNA','balance_A']")[['rule','measure','libraries','estimate','low','high','chr_low','chr_high','upper_change','lower_change']].round(3).to_string(index=False))

def within(d,sides,extra=False):
    rows=[];samples=[]
    for (scope,k),subset in fixed_weights(extra).items():
        mask,w,support=paired_weights(d.landmark,subset,np.ones(len(d),bool))
        fn=chromosome_draws(d.chrom.to_numpy()[mask])
        mass=fn(w.sum(axis=1,keepdims=True))
        for zone,v in sides.items():
            if k!=zone and scope!='complete':continue
            ok=np.min(v[mask],axis=(1,2))>0
            key=dict(scope=scope,assignment=k,region=zone,**support,positive_each=int(ok.sum()))
            h1,l1=oriented(w,v[mask])
            y=v[mask]
            for label in ['ratio','meanlog','pseudocount1','fraction']:
                if label=='ratio':
                    h,l=h1.sum(axis=0),l1.sum(axis=0)
                    obs=np.log2(h/l)
                    boot=np.log2(fn(h1)/fn(l1))
                else:
                    if label=='fraction':
                        values=np.sign(y[:,0]-y[:,1])*.5
                        high,low=oriented(w,np.stack([.5+values,.5-values],axis=1))
                    else:
                        pc=1. if label=='pseudocount1' else .25
                        high,low=oriented(w,np.log2(pc+y))
                    h,l=high.sum(axis=0),low.sum(axis=0)
                    obs=h-l
                    boot=fn(high-low)/mass
                q,z=summaries({**key,'measure':label},obs,boot,h,l)
                rows.extend(q);samples.extend(z)
    out=pd.DataFrame(rows)
    name='adjusted' if extra else 'within'
    write(out,TAB/f'window_rna_{name}.tsv')
    write(pd.DataFrame(samples),TAB/f'window_rna_{name}_libraries.tsv.gz')
    print(out.query("region==assignment and scope in ['complete','within_gene','nonoverlap'] and libraries=='all' and measure in ['meanlog','ratio']")[['scope','region','measure','estimate','low','high','chr_low','chr_high','upper_change','lower_change']].round(3).to_string(index=False))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--extra',action='store_true')
    args=ap.parse_args()
    x,v,d,side=counts()
    if not args.extra:between(x,v)
    within(d,side,args.extra)
