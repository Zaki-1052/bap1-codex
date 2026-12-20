# synthesis/code/verify_mutant.py
"""Independent chromosome reranking of the 12-library sensitivity, from the download."""
from verify import G,read,pd,np,shares,near,weighted_corr,signed_interval


def main():
    a=read(G/'shared_grid.parquet')
    r=read(G/'triples.parquet',['center','same','other','focal','partner','chrom'])
    z=read(G/'grid.parquet')
    assert len(a)==310233 and a.focal.nunique()==3390
    assert np.array_equal(a[r.columns].to_numpy(),r.iloc[a.id].to_numpy())
    keys=pd.MultiIndex.from_arrays([z.chrom,z.start//5000])
    ix=np.column_stack([keys.get_indexer(pd.MultiIndex.from_arrays([a.chrom,a[k]])) for k in ['center','same','other']])
    assert ix.min()>=0
    y=shares(z)
    table=read(G/'mutant_response.tsv')
    check=read(G/'mutant_directions.tsv')
    omits=[]
    for cutoff in [1.,1.5]:
        passes=[]; signs=[]
        for group in ('ctrl','mut'):
            for age in ['P13','adult']:
                for arm in ['same','other']:
                    columns=[f'{age}_{group}_M{k}_ice_area_{arm}' for k in [1,2,3]]
                    score=a[columns].astype('f8').sum(axis=1)
                    if arm=='same':
                        base=score
                    else:
                        passes.append(score>cutoff*base)
                        signs.append(score>base)
        normal=passes[0]&passes[1]
        w=1/a[normal].groupby('focal').focal.transform('size')
        for k,age in enumerate(['P13','adult']):
            row=check[(check.condition==f'other_{cutoff}')&(check.assignment=='ctrl_both')&
                      (check.measured=='mut_'+age)].iloc[0]
            near([normal.sum(),np.average(signs[k+2][normal],weights=w),np.average(passes[k+2][normal],weights=w)],
                 row[['triples','direction','threshold_agree']].to_numpy())
        take=np.logical_and.reduce(passes)
        n=take.sum()
        g=a.focal[take].nunique()
        print('threshold',cutoff,'comparisons',n,'genes',g)
        hold={}
        for key in ['F','T']:
            dat=np.stack([y[key][:,::2].mean(1),y[key][:,1::2].mean(1)],axis=1)
            vals=[]
            for omit in range(20):
                use=take&a.chrom.ne(f'chr{omit}').to_numpy()
                mass=1/a[use].groupby('focal').focal.transform('size').to_numpy()
                i,j,k=ix[use].T
                delta=[]
                for p in [0,1]:
                    u=weighted_corr(dat[i,p],mass)
                    v=weighted_corr(dat[j,1-p],mass)
                    h=weighted_corr(dat[k,1-p],mass)
                    delta.append(np.average(u*(v-h),weights=mass))
                vals.append(np.mean(delta))
            hold[key]=np.asarray(vals)
        hold['F-T']=hold['F']-hold['T']
        for key,arr in hold.items():
            z0=table[(table.condition==f'other_{cutoff}')&table.group.eq('all_four')&
                     table.target.eq(key)&table.stat.eq('rho_gap')]
            assert len(z0)==1
            r=z0.iloc[0]
            near([g,n,arr[0]],r[['genes','rows','value']].to_numpy(),2.e-9)
            print(key,'exact ranks',signed_interval(arr),'fixed intervals',r.lo,r.hi)
            omits.append(arr)
    print('PASS association, order and support in both genotypes at both ages.')


if __name__=='__main__':
    main()
