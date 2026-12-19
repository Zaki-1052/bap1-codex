# investigations/polycomb/code/regional_validation.py
"""Test the sensitivity of normal GC ChIP contrasts to input sharing, batch and GC content."""
import regional_grid as grid
from regional_measures import *
from itertools import combinations

def seqstats(x,region):
    with pysam.FastaFile(str(FA)) as f:
        ans=np.empty((len(x),2))
        for chrom,i in x.groupby('chrom').indices.items():
            seq=f.fetch(chrom)
            a=np.frombuffer(seq.encode(),np.uint8)
            c=np.resize(a,(int(np.ceil(len(a)/1000)),1000))
            assert c.shape[0]==(LENGTHS[chrom]+999)//1000
            gc=((c==ord('G'))|(c==ord('C'))).sum(axis=1)
            cg=((a[:-1]==ord('C'))&(a[1:]==ord('G')))
            cpg=np.bincount(np.flatnonzero(cg)//1000,minlength=len(gc))
            u=np.arange(len(gc))*1000
            g=pd.DataFrame(dict(chrom=chrom,start=u,end=u+1000))
            ok=(clean(g).clean&~overlap_mask(g,bed(GAPS))&(u+1000<=LENGTHS[chrom])).to_numpy()
            m=np.column_stack([gc,cpg,np.ones(len(gc))])*ok[:,None]
            p=np.vstack([np.zeros(3),m.cumsum(axis=0)])
            ix=x.center.to_numpy()[i]//1000
            if region=='center':intervals=[(-2,3)]
            else:
                lo,hi=grid.MAP[region]
                intervals=[(-hi,-lo+1),(lo,hi+1)]
            z=sum(p[(ix+h).clip(0,len(gc))]-p[(ix+a).clip(0,len(gc))] for a,h in intervals)
            ans[i]=z[:,:2]/np.maximum(z[:,2:],1)
    return ans[:,0]/1000,ans[:,1]

def means(y,keys,region):
    a,b=grid.pooled(y,region)
    u=np.log2(b/keys+.1)
    u[~a]=np.nan
    d={}
    for r in grid.PAIRS.itertuples():
        i=SIGNALS.index(r.ip);j=SIGNALS.index(r.input_gsm)
        d[(r.stage,r.rep,'input')]=u[:,j]
        d[(r.stage,r.rep,'IP')]=u[:,i]
        d[(r.stage,r.rep,'corrected')]=u[:,i]-u[:,j]
    return d

def features(y,med,region):
    groups=means(y,med,region)
    keys=['corrected','IP','input']
    each={}
    for age in DEVELOP:
        for k in keys:
            x=[(groups[(age,1,k)]+groups[(age,2,k)])/2]
            x.extend(groups[(age,i,k)] for i in range(3,5 if age=='P12' else 6))
            each[age,k]=np.stack(x,axis=1)
    return each

def contrast(age):
    if age=='P7':
        return {'all':([0,1,2,3],[0,1,2,3]),'no_shared':([0,2,3],[0,1,2,3]),'omit3':([0,2,3],[0,2,3]),
              '12':([0],[0]),'3':([1],[1]),'4':([2],[2]),'5':([3],[3]),'34':([1,2],[1,2]),
              '45':([2,3],[2,3]),'123':([0,1],[0,1])}
    return {'all':([0,1,2],[0,1,2,3]),'common':([0,1,2],[0,1,2]),'12':([0],[0]),
               '3':([1],[1]),'4':([2],[2]),'34':([1,2],[1,2]),'original_A':([0],[0,1]),'original_B':([1,2],[2,3])}

def run():
    x=matched('primary')
    y=grid.fetch_data(x,SIGNALS,['center','outer'])
    med=read(TAB/'regional_reference.tsv').pivot(index='chrom',columns='gsm',values='median').loc[x.chrom,SIGNALS].to_numpy()
    rows=[];consistency=[];markers={}
    for region in ['center','outer']:
        et=features(y,med,region)
        gc,cpg=seqstats(x,region)
        markers[region+'_gc']=gc
        markers[region+'_cpg']=cpg
        for age in ('P7','P12'):
            m=contrast(age)
            for k in ['corrected','IP','input']:
                terms={}
                for scheme,(a,b) in m.items():
                    z=et['P21',k][:,b].mean(axis=1)-et[age,k][:,a].mean(axis=1)
                    assert np.isfinite(z).all()
                    terms[scheme]=z
                    markers[f'{region}_{age}_{k}_{scheme}']=z
                    for tag,v in [('gc',gc),('cpg',cpg),('center',x.center_me3_d.to_numpy()),('outer',x.outer_me3_d.to_numpy()),
                                  ('focal',x.outer_focal_me3_d.to_numpy()),('early',x.center_e_me3_d.to_numpy())]:
                        rows.append(dict(region=region,baseline=age,scale=k,selection=scheme,marker=tag,
                              median=np.median(z),p10=np.quantile(z,.1),p90=np.quantile(z,.9),
                              **stat(v,z,x.chrom.to_numpy(),jk=(tag in ('center','focal') and scheme in ('all','no_shared','common')))))
                for a,b in combinations(m,2):
                    tx=m[a];ty=m[b]
                    independent=not (set(tx[0])&set(ty[0]) or set(tx[1])&set(ty[1]))
                    if not independent:continue
                    consistency.append(dict(region=region,baseline=age,scale=k,a=a,b=b,
                          **stat(terms[a],terms[b],x.chrom.to_numpy(),jk=(a,b) in [('12','34'),('123','45'),('original_A','original_B')])))
                suffix='' if k=='corrected' else '_'+k
                np.testing.assert_allclose(terms['all'],x[f'{region}_P21m{age}{suffix}'],atol=1e-6)
                if age=='P12':
                    for g in ('A','B'):np.testing.assert_allclose(terms['original_'+g],x[f'{region}_P21m{age}{suffix}_{g}'],atol=1e-6)
    r=pd.DataFrame(rows);s=pd.DataFrame(consistency)
    print(r[(r.region=='outer')&(r.scale=='corrected')].pivot(index=['baseline','selection'],columns='marker',values='rho').round(3))
    print(s.query("region=='outer' and ((a=='12' and b=='34') or (a=='original_A' and b=='original_B') or (a=='45' and b=='123'))").round(4).to_string(index=False))
    write(r,TAB/'regional_age_checks.tsv')
    write(s,TAB/'regional_age_concordance.tsv')
    write(pd.concat([x[['landmark','chrom','center']],pd.DataFrame(markers)],axis=1),TAB/'regional_age_sites.tsv.gz',float_format='%.8g')

if __name__=='__main__':run()
