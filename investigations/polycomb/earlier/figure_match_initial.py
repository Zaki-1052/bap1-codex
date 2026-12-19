# investigations/polycomb/code/figure_match.py
"""Test whether the retained Illustrator paths can be reconstructed from the v2 source values."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.sparse import csr_matrix
import pymupdf

from figure_shapes import FIGURE,PATH,ORDER,read,write,TAB

MAGENTA='236,0,140'
PURPLE='46,0,139'


def scale(data,observed):
    # Axis lengths and origin are unknown. Matching sorted coordinates
    # learns one affine map per axis, independently of the order of points.
    a=np.sort(data)
    b=np.sort(observed)
    assert len(a)==len(b) and len(a)>2
    q=np.column_stack([np.ones(len(a)),a])
    alpha,beta=np.linalg.lstsq(q,b,rcond=None)[0]
    v=alpha+beta*data
    return alpha,beta,v,np.max(abs(np.sort(v)-b))


def pca(t):
    table=read(TAB/'figure_pca_points.tsv')
    p=t[(t.x0<220)&(t.y0<175)&t.width.between(4.5,4.8)&t.height.between(4.5,4.8)&t.curves.eq(4)]
    assert len(p)==8 and p.fill.tolist()==['0,0,0']*4+['-']*4
    evidence=[];dots=[]
    for label in ORDER:
        v=table[table.archive.eq(label)]
        assert v.color.nunique()==2 and v.color.str.startswith('rgb(18.').tolist()==[True]*4+[False]*4
        x0,x1,xhat,_=scale(-v.x.to_numpy(),p.x.to_numpy())
        y0,y1,yhat,_=scale(v.y.to_numpy(),p.y.to_numpy())
        residual=np.hypot(xhat-p.x.to_numpy(),yhat-p.y.to_numpy())
        calls=read(PATH[label])
        selected=calls.FDR.le(.05).sum()
        h=read(TAB/f'figure_heatmap_{label}.tsv.gz')
        cells=h[h.width.between(33.,35.)&h.height.lt(1.)]
        check=cells.groupby('x0').size()
        print('PCA',label,'distance in points',np.round(residual,6),'heatmap rows',check.tolist(),flush=True)
        assert len(check)==8 and check.eq(selected).all()
        evidence.append(dict(label=label,FDR05=selected,rows_in_heatmap=check.min(),
                           reported=len(calls),mitochondrial=calls.seqnames.eq('chrM').sum(),heatmap_libraries=len(check),
                           x0=x0,xscale=-x1,y0=y0,yscale=y1,rms=np.sqrt(np.mean(residual**2)),max_error=np.max(residual)))
        for i in range(8):
            dots.append(dict(source=label,condition='mut' if i<4 else 'ctrl',order_in_group=i%4+1,archive_x=v.x.iat[i],
                              archive_y=v.y.iat[i],paper_x=p.x.iat[i],paper_y=p.y.iat[i],dx=xhat[i]-p.x.iat[i],dy=yhat[i]-p.y.iat[i]))
    write(pd.DataFrame(evidence),TAB/'figure_pca_agreement.tsv')
    write(pd.DataFrame(dots),TAB/'figure_pca_transform.tsv')


def match(points,ref,panel):
    if panel=='B':
        a=ref.Fold.to_numpy()
        b=np.log10(ref.FDR.to_numpy())
    elif panel=='C':
        a=ref.Conc.to_numpy()
        b=-ref.Fold.to_numpy()
    assert np.isfinite(a+b).all()
    x0,xscale,x,xerr=scale(a,points.x.to_numpy())
    y0,yscale,y,yerr=scale(b,points.y.to_numpy())
    observed=points[['x','y']].to_numpy()
    estimated=np.column_stack([x,y])
    expected=ref.FDR.le(.05).to_numpy()
    actual=points.fill.eq(MAGENTA).to_numpy()
    assert np.sum(actual)==np.sum(expected)==802
    distance=[]
    assigned=None
    for tolerance in [.001,.002,.005,.01,.02,.05]:
        graph=cKDTree(estimated).sparse_distance_matrix(cKDTree(observed),max_distance=tolerance,output_type='coo_matrix')
        use=expected[graph.row]==actual[graph.col]
        links=csr_matrix((np.ones(use.sum(),dtype='i1'),(graph.row[use],graph.col[use])),shape=graph.shape)
        ids=maximum_bipartite_matching(links,perm_type='column')
        valid=ids>=0
        matched=np.sum(valid)
        if matched==len(ref) and assigned is None:
            assigned=ids.copy()
        distance.append(dict(panel=panel,n=len(ref),n_sig=int(np.sum(actual)),x_offset=x0,x_scale=xscale,
                     y_offset=y0,y_scale=yscale,max_sorted_x=xerr,max_sorted_y=yerr,tolerance=tolerance,
                     support_edges=use.sum(),matched=matched,all_reconstructed=bool(matched==len(ref))))
    z=pd.DataFrame(distance)
    print('geometry',z.round(6).to_string(index=False),flush=True)
    write(z,TAB/f'figure_{panel}_geometry.tsv')
    if assigned is not None:
        assert len(np.unique(assigned))==len(ref)
        mapped=points.iloc[assigned].reset_index(drop=True)
        info=pd.DataFrame(dict(j=mapped.j,x=x,observed_x=mapped.x,y=y,observed_y=mapped.y,
                              residual=np.hypot(mapped.x-x,mapped.y-y),color=mapped.fill,significant=expected))
        write(pd.concat([ref.reset_index(drop=True),info],axis=1),TAB/f'figure_{panel}_mapped.tsv.gz')
    if panel=='C':
        labels=read(TAB/'figure_s5_labels.tsv')
        ticks=labels[labels.y0.between(375,377)&labels.x0.lt(225)]
        vals=ticks.word.astype(int).to_numpy()
        assert set(vals)=={0,5,10,15}
        centers=((ticks.x0+ticks.x1)/2).to_numpy()
        slope,offset=np.polyfit(vals,centers,1)
        # Compare the tick calibration to the units of the exact same plotted
        # counts in log2 versus their conversion to base 10.
        baseline=(points.x.to_numpy()-offset)/slope
        row=[]
        for axis,v in [('Conc',a),('Conc_to_log10',a*np.log10(2.))]:
            err=np.sort(baseline)-np.sort(v)
            row.append(dict(axis=axis,n=len(v),offset=offset,slope=slope,data_offset=x0,data_slope=xscale,
                     median_error=np.median(err),max_abs=np.max(np.abs(err)),rms=np.sqrt(np.mean(err*err))))
        write(pd.DataFrame(row),TAB/'figure_C_ticks.tsv')
        print(row,flush=True)


def panels(t):
    calls=read(PATH['v2'])
    s=t[t.fill.isin([MAGENTA,PURPLE])]
    b=s[s.x0.gt(260)&s.y0.lt(195)]
    c=s[s.x0.lt(240)&s.y0.gt(200)&s.y0.lt(411)]
    assert len(b)==20526 and len(c)==902
    match(b,calls,'B')
    match(c[c.fill.eq(MAGENTA)],calls[calls.FDR.le(.05)],'C')


def trace(t):
    # Only measure the genomic profiles and scale bars on the last panel.
    data=t[t.y0.gt(410)]
    names={'255,165,0':'me1','255,99,71':'adult','67,110,238':'ub','50,205,50':'ac'}
    graph=data[data.fill.isin(names)].copy()
    assert len(graph)==24
    graph['mark']=graph.fill.map(names)
    def gene(x):
        return 'Reck' if x<190 else 'Plxnb1' if x<350 else 'Elovl2'
    graph['gene']=graph.x0.map(gene)
    bars=data[data.edge.eq('35,31,32')]
    assert len(bars)==3 and bars.height.lt(.01).all()
    scale={gene(r.x0):r.width for r in bars.itertuples(index=False)}
    pdf=pymupdf.open(filename=str(FIGURE),filetype='pdf')
    objects=pdf[0].get_drawings()
    details=[];summary=[]
    for (name,mark),u in graph.groupby(['gene','mark']):
        assert len(u)==2
        for gt,r in zip(['ctrl','mut'],u.sort_values('y1').itertuples(index=False),strict=True):
            item=objects[r.j]
            assert len(item['items'])==r.parts and r.parts==r.lines
            stamp=dict(locus=name,assay=mark,condition=gt,j=r.j)
            rows=[]
            for i,(kind,p,q) in enumerate(item['items']):
                assert kind=='l'
                rows.append(dict(**stamp,part=i,x0=p.x,y0=p.y,x1=q.x,y1=q.y))
            z=pd.DataFrame(rows)
            width=np.abs(z.x1-z.x0)
            horizontal=np.abs(z.y1-z.y0)<.002
            upto=z.y0.lt(r.y1-.01)&horizontal&width.gt(.002)
            summary.append(dict(**stamp,segments=len(z),x0=r.x0,x1=r.x1,top=r.y0,bottom=r.y1,
                           baseline=r.y1,bar5k=scale[name],bp_per_point=5000./scale[name],horizontal=upto.sum(),
                           horiz_sum=width[upto].sum(),above_median=width[upto].median(),
                           vertical=(width<.002).sum(),slope=((width>=.002)&~horizontal).sum()))
            details.extend(rows)
    pdf.close()
    write(pd.DataFrame(details),TAB/'figure_D_paths.tsv.gz')
    write(pd.DataFrame(summary),TAB/'figure_D_intervals.tsv')
    print(pd.DataFrame(summary).query("assay=='me1'").round(5).to_string(index=False))


if __name__=='__main__':
    table=read(TAB/'figure_s5_vectors.tsv.gz')
    table['x']=(table.x0+table.x1)/2
    table['y']=(table.y0+table.y1)/2
    pca(table)
    panels(table)
    trace(table)
