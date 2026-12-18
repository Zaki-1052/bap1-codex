# investigations/fragments/identity.py
"""Match fragment profiles with normalized tracks after subtracting the within-genotype mean from both."""
from history_counts import TAGS,DATA,DIR,FD,LD,read,pd,np,hash_file


def transform(a):
    y=np.log1p(a/a.mean(0))
    return y-y.mean(axis=1,keepdims=True)


def match(x,root,panel):
    t=pd.read_parquet(root/'near.parquet',columns=['index_anchor',*x.track],use_threads=False)
    yy=transform(t[x.track].to_numpy(dtype=float))
    a=[]
    for r in x.itertuples():
        name=DIR/(r.sample+'.parquet')
        assert hash_file(name)==r.digest
        z=pd.read_parquet(name,filters=[('source','=',panel)],use_threads=False)
        np.testing.assert_array_equal(t.index_anchor,z.i)
        a.append(z[['proper_500','unique_500']].to_numpy())
    n=len(a)
    base=np.stack(a,axis=-1).astype(float)
    for j,key in enumerate(['proper','unique']):
        xx=transform(base[:,j,:])
        cr=np.corrcoef(xx.T,yy.T)[:n,n:]
        for i,score in enumerate(cr):
            order=np.argsort(-score)
            yield dict(panel=panel,sample=x.iloc[i]['sample'],method=key,n_sites=len(yy),expected=x.iloc[i].track,
                 first=x.iloc[order[0]].track,second=x.iloc[order[1]].track,expected_r=score[i],
                 next_best_r=np.max(np.delete(score,i)),matches=bool(order[0]==i))


if __name__=='__main__':
    allrows=[]
    for tag in TAGS:
        meta=read(DATA/(tag+'_libraries.tsv')).merge(read(DATA/(tag+'_mapping.tsv')),on='sample',validate='one_to_one')
        for gt,q in meta.groupby('gt'):
            for r,p in [(FD,'frank'),(LD,'lineage')]:
                allrows.extend(dict(**a,gt=gt,assay=tag) for a in match(q,r,p))
    out=pd.DataFrame(allrows)
    out.to_csv(DATA/'residual_mapping.tsv',sep='\t',index=False)
    print(out.groupby(['assay','panel','method']).agg(recovered=('matches','sum'),n=('sample','size'),
          minimum=('expected_r','min'),maximum=('expected_r','max'),other_max=('next_best_r','max')))
    print('mismatches\n',out.loc[~out.matches].to_string(index=False))
    assert len(out)==120 and out.matches.all()
