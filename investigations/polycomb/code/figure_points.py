# investigations/polycomb/code/figure_points.py
"""Match vector points in the manuscript to differential results using ordered local neighborhoods."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.optimize import linear_sum_assignment

from figure_match import TAB,PATH,MAGENTA,PURPLE,read,write,scale


def components(a,b,tol):
    links=cKDTree(a).sparse_distance_matrix(cKDTree(b),max_distance=tol,output_type='coo_matrix')
    n=len(a)
    # The exact objective here is an existence proof at subpixel precision, not
    # estimating unique biological row identities for overlapping plot symbols.
    graph=coo_matrix((np.ones(len(links.row)),(links.row,links.col+n)),shape=(2*n,2*n))
    k,groups=connected_components(graph,directed=False)
    ids=np.argsort(groups,kind='stable')
    ends=np.r_[0,np.cumsum(np.bincount(groups))]
    left=np.sum(np.bincount(groups[:n],minlength=k)!=np.bincount(groups[n:],minlength=k))
    print('links',len(links.row),'groups',k,'unequal',left,'largest',(ends[1:]-ends[:-1]).max(),flush=True)
    assigned=np.full(n,-1,dtype='i8')
    for i in range(k):
        block=ids[ends[i]:ends[i+1]]
        l=block[block<n]
        r=block[block>=n]-n
        if min(len(l),len(r))==0:
            continue
        if len(l)==len(r)==1:
            assigned[l]=r
            continue
        # Most non-singletons are tied in FDR. The sorted one-dimensional
        # assignment is sufficient when it already proves the distance bound.
        if len(l)==len(r):
            u=l[np.lexsort((a[l,1],a[l,0]))]
            v=r[np.lexsort((b[r,1],b[r,0]))]
            if np.max(np.sum((a[u]-b[v])**2,axis=1))<=tol**2:
                assigned[u]=v
                continue
        if len(l)*len(r)>2000000:
            # A dense group of near-identical symbols cannot be efficiently
            # represented by a full cost matrix. Preserve a valid partial
            # matching by sorting the leading axis. Report every unmatched point.
            u=l[np.lexsort((a[l,1],a[l,0]))]
            v=r[np.lexsort((b[r,1],b[r,0]))]
            j=0
            for index in u:
                while j<len(v) and b[v[j],0]<a[index,0]-tol:
                    j+=1
                if j<len(v) and np.sum((a[index]-b[v[j]])**2)<=tol**2:
                    assigned[index]=v[j]
                    j+=1
            continue
        distance=np.hypot(a[l,0,None]-b[r,0],a[l,1,None]-b[r,1])
        good=distance<=tol
        cost=np.where(good,distance,100000.)
        first,last=linear_sum_assignment(cost)
        take=good[first,last]
        assigned[l[first[take]]]=r[last[take]]
    return assigned


def solve(tag,points,data):
    x=data.Fold.to_numpy() if tag=='B' else data.Conc.to_numpy()
    y=np.log10(data.FDR.to_numpy()) if tag=='B' else -data.Fold.to_numpy()
    xo,xs,xp,xe=scale(x,points.x.to_numpy())
    yo,ys,yp,ye=scale(y,points.y.to_numpy())
    prediction=np.column_stack([xp,yp])
    truth=points[['x','y']].to_numpy()
    assert np.isfinite(prediction).all() and len(points)==len(data)
    sig=data.FDR.le(.05).to_numpy()
    color=points.fill.eq(MAGENTA).to_numpy()
    print(tag,len(x),'affine sorted errors',xe,ye,'axes',xo,xs,yo,ys,flush=True)
    assert sig.sum()==color.sum()==802
    records=[]
    saved=None
    for tol in [.0015,.003,.006,.012,.025]:
        assigned=np.full(len(data),-1,dtype='i8')
        for status in [True,False]:
            rows=np.flatnonzero(sig==status)
            columns=np.flatnonzero(color==status)
            if len(rows)==0:
                continue
            answer=components(prediction[rows],truth[columns],tol)
            use=answer>=0
            assigned[rows[use]]=columns[answer[use]]
        included=assigned>=0
        actual=assigned[included]
        assert len(np.unique(actual))==len(actual)
        distance=np.linalg.norm(prediction[included]-truth[actual],axis=1)
        assert np.max(distance,initial=0.)<=tol+1.e-9
        item=dict(panel=tag,n=len(data),n_sig=int(sig.sum()),x_offset=xo,x_scale=xs,y_offset=yo,y_scale=ys,
                  max_sorted_x=xe,max_sorted_y=ye,tolerance=tol,matched=included.sum(),
                  max_error=np.max(distance,initial=0.),all_reconstructed=included.all())
        print(item,flush=True)
        records.append(item)
        if saved is None or included.sum()>np.sum(saved>=0):
            saved=assigned
        if included.all():
            break
    use=saved>=0
    centers=np.full_like(prediction,np.nan)
    centers[use]=truth[saved[use]]
    mapped=pd.DataFrame(dict(x=xp,y=yp,matched=use,observed_x=centers[:,0],observed_y=centers[:,1],
                             j=points.j.to_numpy()[saved],residual=np.linalg.norm(centers-prediction,axis=1)))
    mapped.loc[~use,'j']=np.nan
    write(pd.DataFrame(records),TAB/f'figure_{tag}_ordered_geometry.tsv')
    write(pd.concat([data.reset_index(drop=True),mapped],axis=1),TAB/f'figure_{tag}_ordered_points.tsv.gz')
    if tag=='C':
        labels=read(TAB/'figure_s5_labels.tsv')
        ticks=labels[labels.y0.between(375,377)&labels.x0.lt(225)]
        vals=ticks.word.astype(int).to_numpy()
        assert set(vals)=={0,5,10,15}
        slope,offset=np.polyfit(vals,((ticks.x0+ticks.x1)/2).to_numpy(),1)
        projected=(points.x.to_numpy()-offset)/slope
        diagnostic=[]
        for axis,v in [('Conc',x),('Conc_to_log10',x*np.log10(2.))]:
            err=np.sort(projected)-np.sort(v)
            diagnostic.append(dict(axis=axis,n=len(v),offset=offset,slope=slope,data_offset=xo,data_slope=xs,
                     median_error=np.median(err),max_abs=np.max(np.abs(err)),rms=np.sqrt(np.mean(err*err))))
        write(pd.DataFrame(diagnostic),TAB/'figure_C_axis_check.tsv')
        print(diagnostic,flush=True)


if __name__=='__main__':
    table=read(TAB/'figure_s5_vectors.tsv.gz')
    table['x']=(table.x0+table.x1)/2
    table['y']=(table.y0+table.y1)/2
    dots=table[table.fill.isin([MAGENTA,PURPLE])]
    a=dots[dots.x0.gt(260)&dots.y0.lt(195)]
    b=dots[dots.x0.lt(240)&dots.y0.gt(200)&dots.y0.lt(411)&dots.fill.eq(MAGENTA)]
    source=read(PATH['v2'])
    assert len(a)==len(source)==20526
    solve('C',b,source[source.FDR.le(.05)])
    solve('B',a,source)
