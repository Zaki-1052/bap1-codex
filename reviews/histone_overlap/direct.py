# reviews/histone_overlap/direct.py
"""Recount the principal overlapping intervals independently and test differences between effects."""
from fixed import *
import subprocess,tempfile
binary=Path(os.environ['MARINER'])/'bin/bedtools'

def recount(x,y):
    with tempfile.TemporaryDirectory() as root:
        first,second,link=[Path(root)/k for k in ['q.bed','t.bed','links.tsv']]
        base=POS+['row','label']
        x[base].to_csv(first,sep='\t',header=False,index=False)
        y[base].to_csv(second,sep='\t',header=False,index=False)
        with link.open('w') as f:
            subprocess.run([binary,'intersect','-a',first,'-b',second,'-wo'],stdout=f,check=True)
        z=pd.read_table(link,header=None,names=['x'+k for k in base]+['y'+k for k in base]+['bp'])
    for a,b,prefix in [(x,y,'x'),(y,x,'y')]:
        ref='y' if prefix=='x' else 'x'
        count=z.groupby([prefix+'row',ref+'label']).size().unstack(fill_value=0).reindex(a.row,fill_value=0)
        for k in ['up','dn','other']:
            np.testing.assert_array_equal(count[k].to_numpy(),a[k].to_numpy())
    # By sorting all overlaps in descending bp and breaking ties on the opposite start, reconstruct reciprocal choices.
    xkey=z.sort_values(['bp','ystart','yend'],ascending=[False,True,True]).drop_duplicates('xrow')
    ykey=z.sort_values(['bp','xstart','xend'],ascending=[False,True,True]).drop_duplicates('yrow')
    pairs=xkey[xkey.index.isin(ykey.index)]
    assert len(pairs)==x.paired.sum()==y.paired.sum()
    for a,prefix in [(x,'x'),(y,'y')]:
        ref='y' if prefix=='x' else 'x'
        v=a.set_index('row').loc[pairs[prefix+'row']]
        np.testing.assert_array_equal(v.partner_row,pairs[ref+'row'])
        np.testing.assert_array_equal(v.partner_label,pairs[ref+'label'])
    return len(z),len(pairs)

def extract(u,ind):
    return ind.astype(int)
def summarize_cells(chrom,values):
    x=pd.DataFrame(values)
    a=total(x.assign(chrom=chrom.to_numpy()))
    return dict(zip(x.columns,np.vstack([a.sum(axis=0),boot@a]).T))
def rate(z):return z[0]/z[1]
def lnOR(j,m):
    return np.log2((j[0]+.5)*(m[1]-m[0]+.5)/((j[1]-j[0]+.5)*(m[0]+.5)))
def conf(tag,estimate,**vals):
    assert np.isfinite(estimate).all()
    low,high=np.quantile(estimate[1:],[.025,.975])
    return dict(measure=tag,estimate=estimate[0],low=low,high=high,**vals)
def tests(v):
    key=dict(series=v.series.iloc[0],query=v['query'].iloc[0],target=v.target.iloc[0])
    rows=[]
    for pop in ['all','target','reciprocal']:
        u=v.loc[v.paired if pop=='reciprocal' else v.measured if pop=='target' else v.index==v.index].copy()
        labels=u.label
        stats={}
        for a in sign:
            q=labels.eq(a)
            for b in sign:
                h=u.partner_label.eq(b) if pop=='reciprocal' else u[b].gt(0)
                t=summarize_cells(u.chrom,{'a':extract(u,q&h),'n':extract(u,q),'b':extract(u,~q&h),'m':extract(u,~q)})
                stats[(a,b)]=t
        def fields(p,q):
            return dict(**key,population=pop,hits1=int(p[0][0]),n1=int(p[1][0]),hits2=int(q[0][0]),n2=int(q[1][0]))
        for s in sign:
            # Difference in target frequency when the query gains vs loses.
            a=stats['up',s]; b=stats['dn',s]
            i,j=(a['a'],a['n']),(b['a'],b['n'])
            rows.append(conf('pp_gain_vs_loss_query',100*(rate(i)-rate(j)),direction=s,**fields(i,j)))
            # Excess relative odds of hitting target gain vs loss within the selected query.
            a=stats[s,'up']; b=stats[s,'dn']
            i,j=(a['a'],a['n']),(b['a'],b['n'])
            la=lnOR(i,(a['b'],a['m']))
            lb=lnOR(j,(b['b'],b['m']))
            rows.append(conf('diff_log2OR_target_up_minus_down',la-lb,direction=s,**fields(i,j)))
        a=stats['up','up']; b=stats['dn','dn']
        i,j=(a['a'],a['n']),(b['a'],b['n'])
        rows.append(conf('diff_log2OR_gain_gain_minus_loss_loss',lnOR(i,(a['b'],a['m']))-lnOR(j,(b['b'],b['m'])),direction='both',**fields(i,j)))
    return rows
def describe(v):
    q=v.loc[v.paired].copy()
    counts=[]
    for a,b in itertools.product([*sign,'other'],repeat=2):
        k=q.label.eq(a); j=q.partner_label.eq(b)
        counts.append(dict(query=v['query'].iloc[0],target=v.target.iloc[0],direction=a,response=b,hits=int((k&j).sum()),n_query=k.sum(),n_target=j.sum(),paired_n=len(q)))
    return counts
def main(folder):
    print(sys.version,np.__version__,pd.__version__,subprocess.check_output([binary,'--version'],text=True))
    x=pd.read_table(source(folder/'membership.tsv.gz'))
    rows=[];tables=[]
    for series,names in queries.items():
        for a,b in itertools.combinations(names,2):
            u=x[(x.series==series)&(x['query']==a)&(x.target==b)].copy()
            v=x[(x.series==series)&(x['query']==b)&(x.target==a)].copy()
            p,n=recount(u,v)
            print(series,a,b,'all overlaps',p,'reciprocal',n)
            for item in [u,v]:
                rows+=tests(item);tables+=describe(item)
    d=pd.DataFrame(rows);d.to_csv(folder/'direct.tsv',sep='\t',index=False)
    pd.DataFrame(tables).to_csv(folder/'reciprocal.tsv',sep='\t',index=False)
    print(d[((d['query']=='GenoLate')&(d.target=='ATAC')|(d['query']=='ATAC')&(d.target=='GenoLate')|(d['query']=='Dev'))].round(4).to_string(index=False))
    print('PASS')
if __name__=='__main__':main(Path(sys.argv[1]))
