# investigations/architecture/code/recover_s6.py
"""Recover experimental boundary rows via the printed Pearson statistic."""
from boundary import *
from scipy.stats import chi2_contingency
def recover():
    x=pd.read_parquet(W/'s6.parquet',use_threads=False)
    observed=x.iloc[:,6:21].to_numpy()
    n=x.iloc[:,21:36].to_numpy()
    target=x['chi-squared'].to_numpy()
    # Matches audit_s6.py but written as explicit observed/expected counts
    # and checked independently using scipy at a systematic 1/50 of rows.
    blocks=np.stack([observed,n-observed],axis=1)
    exp=blocks.sum(1,keepdims=True)*blocks.sum(2,keepdims=True)/blocks.sum((1,2),keepdims=True)
    calc=((blocks-exp)**2/exp).sum((1,2))
    for j in range(0,len(calc),50):
        assert np.isclose(chi2_contingency(blocks[j]).statistic,calc[j],atol=1e-9,rtol=0)
    a=target.argsort(kind='stable');b=calc.argsort(kind='stable')
    remap=np.empty(len(x),int)
    remap[a]=b
    print('error bound',np.max(abs(target-calc[remap])))
    np.testing.assert_allclose(calc[remap],target,atol=1e-9,rtol=0)
    count=np.searchsorted(calc[b],target+1e-9,side='right')-np.searchsorted(calc[b],target-1e-9)
    print('number of candidates per target',pd.Series(count).value_counts().to_dict())
    # Keep only uniquely matched scores. Show inferred row positions.
    valid=count==1
    z0=x[['chromosome','start (bp)','end (bp)','center (bp)','FDR','chi-squared']].copy()
    z0['count_row_excel']=remap+2
    z0['locus_row_excel']=np.arange(len(x))+2
    z0['candidates']=count
    for k in ['S1','S2','S3','S4','S5']:
        z0[k]=x['cerebellar granule cell stage '+k+' boundary probability'].to_numpy()[remap]
    for k in ['S1','S2']:
        z0['FN'+k]=x['forebrain neuron stage '+k+' boundary probability'].to_numpy()[remap]
        z0['PC'+k]=x['purkinje cell stage '+k+' boundary probability'].to_numpy()[remap]
    z0=z0[valid].copy()
    sort=z0.sort_values('count_row_excel')
    print('ordering',sort.chromosome.ne(sort.chromosome.shift()).sum(),sort['start (bp)'].diff().gt(0).sum())
    print(sort.groupby('chromosome',sort=False)['count_row_excel'].agg(['min','max','size']).to_string())
    print(sort.iloc[:6,:9].to_string(index=False))
    for c,pos in [('chr5',131987500),('chr16',34287500),('chr4',104512500),('chr15',103287500)]:
        h=z0[(z0.chromosome==c)&((z0['center (bp)']-pos).abs()<=4000000)]
        print('Figure S23B',c,pos,h.nlargest(1,'chi-squared').round(4).to_string(index=False))
    write(z0,'recovered_boundaries.tsv.gz')
    return z0.rename(columns={'chromosome':'chrom','start (bp)':'start','end (bp)':'end'})
def run():
    x=recover()
    rows=[]
    for scheme in ('ice','raw'):
        v=read('boundary_'+scheme+'.tsv.gz').drop(columns=['S1','S2','S3','S4','S5'])
        y=v.merge(x.drop(columns='FDR'),on=['chrom','start','end'],validate='1:1')
        for k in [4,8,16]:
            cols=['w'+str(k)+'_'+lib for lib in LIB]
            f=y.dropna(subset=cols)
            mat=f[cols].to_numpy()
            print(scheme,k,len(f),'concurrent',np.mean(z(mat[:,:3].mean(1))*z(f.S2.to_numpy())),np.mean(z(mat[:,6:9].mean(1))*z(f.S4.to_numpy())))
            for label,early,late in [('mature','S2','S4'),('life','S1','S5')]:
                diff=z((f[late]-f[early]).to_numpy())
                baseline=z((f[early]+f[late]).to_numpy())
                for model,Z in [('plain',None),('base',np.column_stack([baseline,baseline**2,pd.get_dummies(f.chrom,dtype=float,drop_first=True)]))]:
                    tab,_=projections(diff,mat,f.chrom.to_numpy(),Z,boot=True)
                    rows.append(tab.assign(axis=label,model=model,scheme=scheme,k=k))
    out=pd.concat(rows)
    write(out,'recovered_effects.tsv')
    print(out.query("axis=='mature' & model=='plain' & scheme=='ice'")[['k','contrast','pearson','estimate','lo','hi','chr_lo','chr_hi']].round(5).to_string(index=False))
if __name__=='__main__':run()
