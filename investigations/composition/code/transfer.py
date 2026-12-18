# investigations/composition/code/transfer.py
"""Test how well the same granule-class methylation difference transfers between regulatory contexts."""
from mixtures import *
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
import pysam

LINE=W/'retained/lineage'
D=DEST/"context.parquet"
DRAW=np.random.default_rng(557103).multinomial(19,np.full(19,1/19),5000)
# Reference only, before use of Bap1 signals. The atlas measured males and females on different plates.
MAT=[f'{k}:GC_mature_P63' for k in ['sa036','sa057']]

def context():
    tiles=pd.read_parquet(TILES)
    peaks=pd.read_parquet(LINE/'loci/anchors.parquet')
    a=pd.read_parquet(LINE/"gc_cpm.parquet",columns=['order',*MAT])
    assert np.array_equal(peaks.order,a.order)
    active=(a[MAT].min(axis=1)>=4).values
    mild=(a[MAT].max(axis=1)>=1).values
    strong=(a[MAT].min(axis=1)>=10).values
    loc=peaks[['chrom','center']].assign(start=peaks.center,end=peaks.center+1)
    wide=tiles.assign(start=tiles.start-1000,end=tiles.end+1000)
    tiles['mature']=overlap_mask(tiles,loc.loc[active])
    tiles['strong']=overlap_mask(tiles,loc.loc[strong])
    tiles['quiet']=~overlap_mask(wide,loc.loc[mild])
    assert (tiles.mature&tiles.quiet).sum()==0
    # Alternate classification with different ascertainment.
    f=pd.read_parquet(W/'retained/development/frank/anchors.parquet')
    active=f.P60_support.ge(2)
    tiles['DHS']=overlap_mask(tiles,f.loc[active])
    tiles['noDHS']=~overlap_mask(wide,f.loc[f.P60_support.ge(1)])
    with pysam.FastaFile(str(FA)) as db:
        tiles["gc"]=0.
        for chrom,idx in tiles.groupby('chrom').groups.items():
            seq=np.frombuffer(db.fetch(chrom).upper().encode(),np.uint8)
            cg=(seq==ord('G'))|(seq==ord('C'))
            a=np.cumsum(np.r_[False,cg],dtype="i4")
            z=tiles.loc[idx]
            tiles.loc[idx,'gc']=(a[z.end]-a[z.start])/SIZE
    print("tile counts",tiles[['mature','quiet','strong','DHS','noDHS','away']].sum().to_dict())
    tiles.to_parquet(D,index=False,compression='zstd')

def score(tiles,tr):
    m=tiles[[f"{k}_{tr}_m" for k in MAJOR]].to_numpy()
    n=tiles[[f"{k}_{tr}_n" for k in MAJOR]].to_numpy()
    # Joint six-class coverage. The discriminator is learned entirely from normal reference cells.
    good=n.min(axis=1)>=8
    center=(m.sum(1)+.75)/(n.sum(1)+1)
    x=(m+5*center[:,None])/(n+5)
    degree=(x[:,1:].mean(axis=1)-x[:,0])*100
    return good,x,degree

def fit(df,X,treat):
    logCG=np.log(df.n.to_numpy())
    z=np.column_stack([X,X*X,df.gc,df.gc**2,logCG,logCG**2])
    # Include marker strength and interaction terms. One held-out reference half remains for auditing.
    diff=X[:,1:].mean(axis=1)-X[:,0]
    z=np.column_stack([z,diff*diff,diff*df.gc,diff*logCG,X[:,0]*logCG,logCG*df.gc])
    a=StandardScaler().fit_transform(z)
    model=LogisticRegression(alpha=.005,solver="newton-cholesky",max_iter=80,tol=1e-9,random_state=0).fit(a,treat)
    assert np.max(model.n_iter_)<model.max_iter
    pred=model.predict_proba(a)[:,1]
    w0=treat*(1-pred)
    w1=(~treat)*pred
    w=np.vstack([w0/w0.sum(),w1/w1.sum()])
    imb=np.abs((w[0]-w[1])@a).max()
    assert imb<.005
    return w,imb

def reference_bin_estimates(df,keys):
    # Inputs are sparse site-level measurements. A held-out comparison uses type-specific
    # means at the measured dyads. Correcting their coverage using the lab template is a sensitivity.
    book={}
    for name in keys:
        for h in [0,1]:
            a=df[f"{name}_{h}_m"].to_numpy()
            b=df[f"{name}_{h}_n"].to_numpy()
            book[name,h]=np.divide(100.*a,b,out=np.full(len(df),np.nan),where=b>0)
    return book

def tilemeans(data,tiles):
    v=np.empty((len(tiles),data.shape[1]))
    first=tiles['first'].to_numpy()
    end=first+tiles.n.to_numpy()
    for j in range(data.shape[1]):
        total=np.cumsum(np.r_[0.,data[:,j]],dtype='f8')
        v[:,j]=(total[end]-total[first])/tiles.n.to_numpy()
    return v

def lab_values(mode,tiles):
    # Store 5mCG and 5hmCG separately as well for comparison. Source alignment is identical to panel.py.
    y=lab(mode)
    if mode=="mod":
        # The 27 newly missing positions have been excluded with their whole
        # tiles below. Remove NaN contributions to the genome prefix only.
        return {mode:tilemeans(np.nan_to_num(y,nan=0.),tiles)}
    sums=tilemeans(y,tiles)
    h=np.empty_like(y)
    ref=get_grid()
    for j,c in enumerate(AUTO):
        b,e=np.searchsorted(ref,np.array([j+1,j+2])*SHIFT)
        with np.load(C/f"{c}.npz") as z:
            v=z['rates'];ok=(v>=0).all(axis=(1,2))
            h[b:e]=v[ok,8:,1]*.1
    hm=tilemeans(h,tiles)
    return dict(sum=sums,h=hm,m=sums-hm)

def chrom_bootstrap(df,w,y):
    ch=df.chrom.str[3:].astype('i4').values-1
    numer=np.column_stack([np.bincount(ch,weights=v*y,minlength=19) for v in w])
    denom=np.column_stack([np.bincount(ch,weights=v,minlength=19) for v in w])
    sample=(DRAW@numer)/(DRAW@denom)
    return np.quantile(sample[:,0]-sample[:,1],[.025,.975])

def project(mode):
    df=pd.read_parquet(D)
    if mode=="mod":
        available=np.load(DEST/'late_export_available.npy')
        assert np.array_equal(available,np.isfinite(lab(mode)).all(axis=1))
        first=df['first'].to_numpy()
        end=first+df.n.to_numpy()
        bad=np.cumsum(np.r_[0,~available])
        keep=bad[end]==bad[first]
        print("tiles excluded because a lab CG is absent in the new export",sum(~keep),flush=True)
        df=df.loc[keep].copy().reset_index(drop=True)
    data=lab_values(mode,df)
    refs=reference_bin_estimates(df,NAMES)
    specs=[];support=[];est=[];rows=[];library=[]
    for tr in [0,1]:
        good,profiles,degree=score(df,tr)
        for pop,treated,base in [('P63',df.mature,df.quiet),('P63_strong',df.strong,df.quiet),('P60_DHS',df.DHS,df.noDHS)]:
            for tag,chosen in [('greater15',degree>=15),('greater25',degree>=25),
                               ('variable',degree>=5),('all',degree>-101),('opposite',degree<=-15)]:
                idx=np.flatnonzero(good&chosen&(treated|base))
                case=treated.to_numpy()[idx]
                sub=df.iloc[idx]
                header=dict(train=tr,panel=pop,group=tag,active=int(case.sum()),comparison=int((~case).sum()))
                if min(sum(case),sum(~case))<100:
                    print("insufficient",header,flush=True)
                    support.append(dict(**header,used=False))
                    continue
                w,imb=fit(sub,profiles[idx],case)
                ess1,ess2=1/(w*w).sum(axis=1)
                support.append(dict(**header,used=True,ess_active=ess1,ess_comparison=ess2,max_imbalance=imb,
                       diff_active=w[0]@degree[idx],diff_comparison=w[1]@degree[idx]))
                # The other half provides the observed difference in cell identities AFTER balancing.
                # Use the same blind positions and retain missing fractions per class.
                for name in NAMES:
                    measure=refs[name,1-tr][idx]
                    observed=np.isfinite(measure)
                    coverage=w@observed
                    scores=(w@np.nan_to_num(measure))/coverage
                    specs.append(dict(**header,cell=name,active_pp=scores[0],comparison_pp=scores[1],
                                disparity=scores[0]-scores[1],coverage_active=coverage[0],coverage_comparison=coverage[1]))
                if tag=='greater15':
                    rows.append(sub[COLUMNS].assign(train=tr,panel=pop,positive=case,weight=w[0]+w[1],strength=degree[idx]))
                for typ,v in data.items():
                    pred=w@v[idx]
                    target=pred[:,4:]-pred[:,:4]
                    point=target[0]-target[1]
                    margin=t.ppf(.975,3)*point.std(ddof=1)/2
                    low,high=chrom_bootstrap(sub,w,(v[idx,4:]-v[idx,:4]).mean(1))
                    est.append(dict(**header,mark=typ,active_ctrl=pred[0,:4].mean(),comparison_ctrl=pred[1,:4].mean(),
                       active_pp=target[0].mean(),comparison_pp=target[1].mean(),contrast=point.mean(),
                       lo=point.mean()-margin,hi=point.mean()+margin,chr025=low,chr975=high))
                    library.append(pd.DataFrame(dict(**header,mark=typ,sample=SAMPLES.sample_id,active_value=pred[0],comparison_value=pred[1])))
                print(tr,pop,tag,header['active'],header['comparison'],int(ess1),int(ess2),round(est[-len(data)]['contrast'],3),flush=True)
    for key,records in [('profiles',specs),('support',support),('effects',est)]:
        write(pd.DataFrame(records),TAB/f"transfer_{key}_{mode}.tsv")
    write(pd.concat(library),TAB/f"transfer_libraries_{mode}.tsv.gz")
    pd.concat(rows).to_parquet(TAB/f"transfer_tiles_{mode}.parquet",index=False,compression="zstd")
    print(pd.DataFrame(est).query("mark==@mode and group=='greater15'").round(3).to_string(index=False))

if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument('--prepare',action='store_true')
    parser.add_argument('--mode',default='sum',choices=['sum','mod'])
    args=parser.parse_args()
    if args.prepare:context()
    project(args.mode)
