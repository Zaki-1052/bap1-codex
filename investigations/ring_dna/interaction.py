# investigations/ring_dna/interaction.py
"""Does the acetylation-associated DNA difference narrow preferentially at joint gains?"""
from contrasts import *
from scipy.stats import rankdata


def order(a,b,axis=0):
    """AUC statistic. Fraction of (group A,group B) pairs with A higher, awarding half to a tie."""
    x=np.concatenate([a,b],axis=axis)
    n,m=a.shape[axis],b.shape[axis]
    r=rankdata(np.round(x,6),method='average',axis=axis)
    return (np.take(r,np.arange(n),axis=axis).sum(axis)-n*(n+1)/2)/(n*m)


def measures(y,groups):
    # Inputs have dimensions sites, libraries, forms. Each mean below leaves all libraries separate.
    a,b,c,d=[y[i] for i in groups]
    yield 'mean',np.stack([q.mean(0) for q in (a,b,c,d)])
    for qq in (.25,.50,.75,.90):
        yield 'q'+str(int(100*qq)),np.stack([np.quantile(t,qq,axis=0) for t in (a,b,c,d)])
    for threshold in (5,15,30,50):
        yield 'above'+str(threshold),np.stack([100*(t>threshold).mean(0) for t in (a,b,c,d)])
    # Set the second item within each pair to 50% for the AUC contrast, so that a negative value
    # means a larger portion of the population has lower modification in the active group.
    def mid(a,b):return 100*order(a,b)
    ref=np.full(a.shape[1:],50.)
    yield 'AUC',np.stack([mid(a,b),ref,mid(c,d),ref])
    # A direct comparison of all P12 and adult libraries of both genotypes at the same weights.
    assert y.shape[1:]==(16,3)


def groups(x):
    for panel in PANELS:
        primary=x.panel.eq(panel)&x.ub_direction.eq('gain')
        a=primary&x.ring_direction.eq('gain')
        c=primary&x.ring_direction.eq('other')
        for spec,condition,activity in [
            ('main',x.selected,x.ctrl_ac),
            ('high_CpG',(x.N_core>=4)&(x.N_flank>=6),x.ctrl_ac),
            ('clear_center',x.visible_200.eq(1),x.ctrl_ac),
            ('isolated',x.isolated,x.ctrl_ac),
            ('no_6_8_9',~x.chrom.isin(['chr6','chr8','chr9']),x.ctrl_ac),
            ('distant',~x.cgi&(x.tss_dist>2000),x.ctrl_ac),
            ('earlier_pair',~a|robust(x,1,'replication'),x.ctrl_ac),
            ('strict',~a|robust(x,1,'both'),x.ctrl_ac),
            ('strict_plus_ub',~a|robust(x,1,'H2A'),x.ctrl_ac),
            ('P12',x.selected,x.young_ac)]:
            g=[np.flatnonzero(q&s&condition) for q in [a,c] for s in [activity,~activity]]
            if min(map(len,g))<10:continue
            assert np.unique(np.concatenate(g)).size==sum(map(len,g))
            yield dict(panel=panel,spec=spec),g


def contrasts(mat):
    # First, four elementary means, then within-gain and below-cutoff differences, then interaction.
    transforms=np.vstack([np.eye(4),[1,-1,0,0],[0,0,1,-1],[1,-1,-1,1],[1,0,-1,0],[0,1,0,-1]])
    y=np.tensordot(transforms,mat,axes=([1],[0]))
    lab=['both_active','both_other','ub_active','ub_other','ac_gap_both','ac_gap_ub','difference','ring_active','ring_other']
    return dict(zip(lab,y))


def chr_uncertainty(x,g,m,study):
    chrom=x.chrom.to_numpy()
    use=study in ['mean','AUC']
    if not use:return {}
    est=[]
    for c in [None]+AUTO:
        take=[i[chrom[i]!=c] for i in g]
        if min(map(len,take))<1:return {}
        if study=='mean':
            u=np.stack([m[i].mean(0) for i in take])
        else:
            a,b,d,e=[m[i] for i in take]
            ref=np.full(a.shape[1:],50.)
            u=np.stack([100*order(a,b),ref,100*order(d,e),ref])
        est.append(contrasts(u))
    stats={}
    for key in est[0]:
        a=np.stack([j[key] for j in est]).reshape(20,4,4,3).mean(2)
        early=a[:,1]-a[:,0]
        late=a[:,3]-a[:,2]
        vals=dict(P12=early,adult=late,age_interaction=late-early,adult_ctrl=a[:,2],adult_mut=a[:,3])
        stats[key]={}
        for name,r in vals.items():
            point,lo,hi=interval(r)
            stats[key].update({name+'_genomic':point,name+'_chr_lo':lo,name+'_chr_hi':hi})
    return stats


def run():
    x=properties()
    a,v,_,_=read_set()
    np.testing.assert_array_equal(x.center,a.center)
    summary=[];rows=[];single=[]
    for info,g in groups(x):
        tag={**info,**{f'n{i+1}':len(r) for i,r in enumerate(g)}}
        print(tag,flush=True)
        for window,m in [('core',v[:,0]),('near',v[:,1]),('flank',v[:,2]),('spatial',v[:,0]-v[:,2])]:
            for spec,mat in measures(m,g):
                if (info['spec']!='main' or window!='core') and spec not in ['mean','AUC']:continue
                if window=='spatial' and spec!='mean':continue
                if spec=='AUC' and info['spec']!='main':continue
                genomic=chr_uncertainty(x,g,m,spec)
                for label,w in contrasts(mat).items():
                    if spec=='AUC' and label not in ['ac_gap_both','ac_gap_ub','difference']:continue
                    if label in genomic:jk=genomic[label]
                    else:jk={}
                    header=dict(**tag,metric=spec,region=window,group=label)
                    summary.append((header,jk))
                    rows.append(w)
        if info['spec']=='main':
            for ix,key in zip(g,['both_active','both_other','ub_active','ub_other']):
                c=x.iloc[ix][['panel','row','chrom','center','ub_direction','ring_direction','ac_direction','ctrl_ac',
                           'ctrl_me3','young_ac','young_me3','nearest_name','N_core','N_flank']].copy()
                c['group']=key
                for j,mark in enumerate(FORMAT):
                    s=v[ix,0,:,j].reshape(len(ix),4,4)
                    for k,l in enumerate(SAMPLES):c[mark+'_'+l]=s[:,k].mean(1)
                single.append(c)
    raw=np.stack(rows)
    stats=estimates(raw)
    table=[]
    for i,(h,terms) in enumerate(summary):
        for j,k in enumerate(FORMAT):
            q={**h,'mark':k,**{label:z[i,j] for label,z in stats.items()},**{field:y[j] for field,y in terms.items()}}
            for name in ['adult','P12','age_interaction']:
                if name+'_genomic' in q:np.testing.assert_allclose(q[name],q[name+'_genomic'],atol=1e-6)
            table.append(dict(**q,**dict(zip(BIO.sample_id,raw[i,:,j]))))
    z=pd.DataFrame(table)
    write(z,TAB/'group_interaction.tsv.gz',float_format='%.10g')
    write(pd.concat(single),TAB/'group_summits.tsv.gz',float_format='%.10g')
    print(z.query("panel=='ub' and spec=='main' and mark=='total' and region=='core' and group in ['ac_gap_both','ac_gap_ub','difference']")[
        ['metric','group','P12_ctrl','P12_mut','adult_ctrl','adult_mut','adult','adult_lo','adult_hi','adult_chr_lo',
         'adult_chr_hi','age_interaction','age_interaction_lo','age_interaction_hi']].round(3).to_string(index=False))


if __name__=='__main__':run()
