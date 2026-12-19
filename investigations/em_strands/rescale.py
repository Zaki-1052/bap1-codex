# investigations/em_strands/rescale.py
"""Reconstruct the local dilution statistic with unrelated choices of orientation.

A strand gap and a neighbor contrast are observed at the same position(s).
Cross-product equality is necessary for a common local affine distortion.
"""
from sides import decode, raw_sets, TAB, PAIRS, np, pd, write, read, t, R
from join import reference
from collections import defaultdict

LABELS=['gap_C','gap_M','neighbor_C','neighbor_M','Mc_times_Cn','Cc_times_Mn','residual']
GROUPS=['gain','gain_KR','gain_Aclow','gain_neither_noac','loss']
CHECK=R/'reviews/em_alternatives/results/local_screens.tsv.gz'


def outside(frame):
    registry=reference()
    np.testing.assert_array_equal(frame.pos0,registry['pos'])
    np.testing.assert_array_equal(frame.chrom.str[3:].astype(int),registry['chrom'])
    w=registry['WGBS']
    q=registry['nano'].reshape(len(w),2,2,2,7)
    for name,x in [('seven_weeks',w[:,:2]),('older',w[:,2:])]:
        valid=registry['same_mm9']&(x[...,1].min((1,2))>=3)
        a=np.full((len(w),2),np.nan)
        a[valid]=100*(x[valid,...,0]/x[valid,...,1]).mean(1)
        yield name,a
    good=(q[...,:3].sum(4).min((1,2,3))>=5)
    y=q[good].sum(2)
    z=np.full((len(w),2),np.nan)
    z[good]=100*(y[...,:2].sum(-1)/y[...,:3].sum(-1)).mean(1)
    yield 'nanopore',z


def orientations(other):
    # Each endpoint contributes a signed gap. Tie-breaking without a real
    # difference in the selector would not identify the orientation.
    return np.sign(np.round(other,9))


def calculate(matrix,chrom):
    n=np.bincount(chrom,minlength=20)
    parts=np.stack([np.bincount(chrom,weights=y,minlength=20) for y in matrix.T],axis=1)
    assert n[0]==0 and np.isfinite(parts).all()
    p=(parts.sum(0,keepdims=True)-parts)/(n.sum()-n[:,None])
    np.testing.assert_allclose(p[0],matrix.mean(0),atol=1.e-8)
    return p


def estimate(f,y,n):
    ext=dict(outside(f))
    counts=[];results=defaultdict(list)
    valid=(n.min((1,2))>=3)
    chrom=f.chrom.str[3:].astype(int).to_numpy()
    pos=f.pos0.to_numpy('i8')
    key=chrom*10**9+pos//500
    original=read(CHECK,dtype={'screen':str})
    old=original.query("minimum==3 and orientation=='other_sex' and separation=='all'").set_index(['group','pair','screen'])
    for j,pair in enumerate(PAIRS):
        h=(j+2)%4
        selectors=dict(extra_ctrl=y[:,h],extra_mut=y[:,h+4],
                  extra_both=.5*(y[:,h]+y[:,h+4]),**ext)
        for s0 in '12':
            screen=s0+str(3-int(pair[1]))
            masks=raw_sets(f,screen)
            for group in GROUPS:
                a=np.where(masks[group])[0]
                good=(key[a[:-1]]==key[a[1:]])&valid[a[:-1]]&valid[a[1:]]
                l,r=a[:-1][good],a[1:][good]
                assert np.all(pos[l]<pos[r]) and np.all(pos[r]-pos[l]<500)
                indices=np.column_stack([l,r])
                u=y[indices][:,:,[j,j+4],:]
                strand=u[...,0]-u[...,1]
                mean=u.mean(-1)
                for name,choice in selectors.items():
                    base=choice[indices]
                    eligible=np.isfinite(base).all((1,2))
                    sg=orientations(base[...,0]-base[...,1])
                    scale=(base.mean(-1)[:,0]-base.mean(-1)[:,1])
                    sb=orientations(scale)
                    for low,high in [(2,499),(2,30),(31,100),(101,499)]:
                        if high-low<497 and group!='gain':continue
                        sample=eligible&((pos[r]-pos[l])>=low)&((pos[r]-pos[l])<=high)
                        for test in ['strand_mean','strand_strand']:
                            if test=='strand_mean':
                                # Interleave the left and right orientations independently.
                                who,endpoint=np.where(sample[:,None]&(sg!=0)&(sb!=0)[:,None])
                                gap=strand[who,endpoint]*sg[who,endpoint,None]
                                between=(mean[who,0]-mean[who,1])*sb[who,None]
                            else:
                                # Compare attenuation of an initially larger vs smaller
                                # gap within each neighboring pair on an external rank.
                                magnitude=abs(base[...,0]-base[...,1])
                                order=orientations(magnitude[:,0]-magnitude[:,1])
                                who=np.where(sample&(sg!=0).all(1)&(order!=0))[0]
                                endpoint=(order[who]<0).astype(int)
                                gap=strand[who,endpoint]*sg[who,endpoint,None]
                                between=strand[who,1-endpoint]*sg[who,1-endpoint,None]
                            meta=dict(group=group,source=name,endpoint=test,low=low,high=high)
                            e1=gap[:,1]*between[:,0]
                            e2=gap[:,0]*between[:,1]
                            assert len(who)>=30
                            hpanel=np.column_stack([gap,between,e1,e2,e1-e2])
                            use=l[who]
                            z=calculate(hpanel,chrom[use])
                            if test=='strand_mean' and name=='extra_ctrl' and group in ('gain','loss') and high-low==497:
                                row=old.loc[(group,pair,screen)]
                                np.testing.assert_allclose(z[0],row[LABELS].to_numpy(float),atol=1.e-7)
                                assert row.distinct_pairs==len(np.unique(use)) and row.directions==len(who)
                                print('verified review',group,pair,screen,len(who),z[0,-1],flush=True)
                            counts.append(dict(**meta,pair=pair,screen=screen,directions=len(who),
                                distinct_pairs=len(np.unique(use)),windows=len(np.unique(key[use])),
                                **dict(zip(LABELS,z[0]))))
                            results[tuple(meta.items())].append(z)
    return pd.DataFrame(counts),results


def report(z):
    out=[]
    for key,rows in z.items():
        x=np.stack(rows)
        assert x.shape==(8,20,len(LABELS))
        metrics=dict(zip(LABELS,np.moveaxis(x,-1,0)))
        for name,a,b in [('ratio_products',4,5),('ratio_gap',1,0),('ratio_neighbor',3,2)]:
            if x[:,:,b].min()>0:metrics[name]=x[:,:,a]/x[:,:,b]
        for label,v in metrics.items():
            avg=v.mean(0)
            h=t.ppf(.975,18)*np.sqrt(18)*np.std(avg[1:])
            out.append(dict(**dict(key),metric=label,value=avg[0],lo=avg[0]-h,hi=avg[0]+h,
                         **dict(zip(PAIRS,v[:,0].reshape(4,2).mean(1)))))
    return pd.DataFrame(out)


if __name__=='__main__':
    f,v,n,_=decode()
    screen,accum=estimate(f,v,n)
    result=report(accum)
    write(screen,TAB/'rescaling_screens.tsv.gz',float_format='%.12g')
    write(result,TAB/'rescaling.tsv.gz',float_format='%.12g')
    print(result.query("low==2 and high==499 and endpoint=='strand_mean'").pivot(
          index=['group','source'],columns='metric',values='value').round(3).to_string())
    print(result.query("low==2 and high==499 and endpoint=='strand_strand' and group=='gain' and metric=='residual'").round(3).to_string())
