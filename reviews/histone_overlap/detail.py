# reviews/histone_overlap/detail.py
"""Reconstruct archived base-pair odds and check the effect of which developmental intervals can be tested."""
from fixed import *

def intersect(a,b):
    z=bf.overlap(a[POS],b[POS],how='inner',return_overlap=True)
    return union(z.assign(start=z.overlap_start,end=z.overlap_end))
def size(x):return int((x.end-x.start).sum())
def historical(out):
    rows=[]
    for k,root in [('adult',HM),('development',AGE)]:
        d=pd.read_csv(source(ROOT/'sources'/(k+'_candidate.csv')))
        names=d.QuerySet.unique()
        b={q:union(clean(intervals(root/'beds'/(q+'.bed')))) for q in names}
        for q in names:
            prefix=q.split('_')[0]
            path=root/'beds'/(prefix+'_consensus.bed') if k=='adult' else root/'universes'/('U_'+prefix+'.bed')
            space=union(clean(intervals(path)))
            x=intersect(b[q],space)
            for t in names:
                y=intersect(b[t],space)
                n=size(space)
                overlap=covered_bp(x,y)
                a,b1,c,e=overlap,size(x)-overlap,size(y)-overlap,n-size(x)-size(y)+overlap
                odds=np.clip(np.log2((a+.5)*(e+.5)/((b1+.5)*(c+.5))),-10,10)
                orig=d[(d.QuerySet==q)&(d.TargetSet==t)].iloc[0]
                assert min(a,b1,c,e)>=0 and overlap==orig.overlap_bp,(q,t,overlap,orig.overlap_bp)
                np.testing.assert_allclose(odds,orig.log2OR,atol=1e-10)
                rows.append(dict(run=k,query=q,target=t,background_bp=n,query_bp_before=size(b[q]),query_bp_after=size(x),
                     target_bp_before=size(b[t]),target_bp_after=size(y),overlap_bp=a,log2OR=odds,z=orig.z,
                     opposing_sign=np.sign(odds)!=np.sign(orig.z)))
    data=pd.DataFrame(rows)
    print('Opposite signs among different contrasts')
    sel=data['query'].str.split('_').str[0].ne(data.target.str.split('_').str[0])
    print(data.loc[sel].groupby('run').opposing_sign.agg(['size','sum']))
    data.to_csv(out/'bp_odds.tsv',sep='\t',index=False)

def classify(out):
    x=pd.read_table(source(out/'membership.tsv.gz'))
    d=x[(x['query']=='Dev')].copy()
    ac=counts(d,intervals(CONS/'Epi/K27ac_ctrl.bed'))>0
    me=counts(d,intervals(CONS/'Epi/K27me3_ctrl.bed'))>0
    d['context']=np.select([ac&~me,me&~ac,ac&me],['ac_only','me3_only','both'],default='neither')
    a=[];pairs=[];support=[]
    for target,g in d.groupby('target'):
        for label,w in g.groupby('label'):
            support.append(dict(target=target,direction=label,n=len(w),hits_any=w.measured.sum(),paired=w.paired.sum()))
        t=g[g.paired].reset_index(drop=True)
        for group,r in t.groupby('context'):
            if group=='both':continue
            for label in sign:
                s=calculate(r,r.label.eq(label).to_numpy(),r.partner_label.eq(label).to_numpy())
                a.append(dict(target=target,group=group,direction=label,**s))
        z=t[['chrom','row','partner_row','label','partner_label','context']].copy()
        p=input_table('Dev')
        q=input_table(target)
        left=p.set_index('row').loc[z.row]
        right=q.set_index('row').loc[z.partner_row]
        z['bp']=np.minimum(left.end.to_numpy(),right.end.to_numpy())-np.maximum(left.start.to_numpy(),right.start.to_numpy())+1
        z['fraction_smaller']=z.bp/np.minimum(left.width.to_numpy(),right.width.to_numpy())
        z['fraction_larger']=z.bp/np.maximum(left.width.to_numpy(),right.width.to_numpy())
        z['abs_summit_separation_bp']=np.abs((left.Summit_Start.to_numpy()+left.Summit_End.to_numpy())/2-(right.Summit_Start.to_numpy()+right.Summit_End.to_numpy())/2)
        assert z.bp.gt(0).all()
        z['target']=target
        for attr in ['bp','fraction_smaller','fraction_larger','abs_summit_separation_bp']:
            print(target,attr,z[attr].notna().sum(),'quartiles',z[attr].quantile([.25,.5,.75]).round(4).tolist())
        pairs.append(z)
    pd.concat(pairs).to_csv(out/'development_pairs.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(a).to_csv(out/'paired_context.tsv',sep='\t',index=False)
    pd.DataFrame(support).to_csv(out/'support.tsv',sep='\t',index=False)
if __name__=='__main__':
    folder=Path(sys.argv[1])
    print(sys.version,pd.__version__,np.__version__,bf.__version__)
    historical(folder)
    classify(folder)
    manifest(folder/'detail_inputs.tsv')
    print('PASS')
