# investigations/spatial/matched.py
"""Compare 5mCG and 5hmCG in the same elements and in the flanks, without DMR selection."""
from itertools import product
import numpy as np
from scipy import stats
from measure import *
from regions import clean

HERE=Path(__file__).resolve().parent
DIR=HERE/"results"
DIR.mkdir(exist_ok=True)
MATRIX=W/"retained/spatial"
MATRIX.mkdir(exist_ok=True,parents=True)
BIO=qc_samples()
assert list(BIO.condition)==(["control"]*4+["mutant"]*4)*2
assert list(BIO.sex)==(["female"]*2+["male"]*2)*4
assert list(BIO.batch)==[3]*8+[1,2]*4
ALIAS=["p12_ctrl","p12_mut","adult_ctrl","adult_mut"]
MARKS=["mc","hmc","sum"]
CONTRASTS=["p12","adult","interaction","wt_maturation","mut_maturation"]
ASSAYS=["atac","ac","ub","me3","ring"]

def components(mat):
    return np.concatenate([mat,mat.sum(-1,keepdims=True)],axis=-1)

def group_means(mat):
    return mat.reshape(*mat.shape[:-2],4,4,mat.shape[-1]).mean(-2)

def describe(g):
    """With groups along the penultimate dimension."""
    a,b,c,d=np.moveaxis(g,-2,0)
    return np.stack([b-a,d-c,(d-c)-(b-a),c-a,d-b],axis=-2)

def extract_panel(name):
    parts={}
    for w in ["core","near","local"]:
        df=fetch(name,w)
        if w=="core":
            keep=["row","chrom","center","Fold","FDR","Conc_ctrl","Conc_mut","direction","clean","tss_dist","cgi",
                  "tss_dist_coding","ctcf_peak","ctcf_motif","peak_ctrl_atac","peak_ctrl_ac","protein_body",
                  "wt_active_enh","wt_active_prom","wt_biv","wt_poly"]
            meta=df[keep].copy()
            wide=clean(df[COLUMNS],1800)
            meta["clean_2k"]=wide.clean
            meta["clean_20k"]=clean(df[COLUMNS],19800).clean
            assert np.array_equal(df.start,df.center-200) and np.array_equal(df.end,df.center+201)
        assert df.row.equals(meta.row)
        n=df.ncg.to_numpy()
        a=cgrates(df)
        assert np.array_equal(np.isfinite(a).all(axis=(1,2)),n>0)
        parts[w]=(n,np.nan_to_num(a)*n[:,None,None])
    counts=[];rates=[]
    for outer,inner in [("core",None),("near","core"),("local","near")]:
        n,y=parts[outer]
        if inner is not None:
            n=n-parts[inner][0]
            y=y-parts[inner][1]
        assert np.all(n>=0) and y.min()>-1e-4 and (y.sum(axis=2)-n[:,None]*1.001).max()<1e-4
        y=np.divide(y,n[:,None,None],out=np.full_like(y,np.nan),where=(n>0)[:,None,None])
        counts.append(n)
        rates.append(np.clip(y,0,1))
    n=np.column_stack(counts)
    p=np.stack(rates,axis=1)
    # Direct core vs disjoint shoulder contrast, region by region.
    # BigWig values have exactly three decimal places. Recover their integer sums to prevent
    # near-zero sign flips from floating-point subtraction in the flanks.
    expressed=p*n[:,:,None,None]*1000
    assert np.nanmax(abs(expressed-np.rint(expressed)))<.1
    denom=np.where(n==0,np.nan,n)[:,:,None,None]
    p=np.rint(expressed)/(denom*1000)
    return meta,n,components(100*p)

def adjust_ols(Y, X, k):
    """OLS with library replication. Input Y has libraries on the first axis."""
    df=len(X)-np.linalg.matrix_rank(X)
    iv=np.linalg.inv(X.T@X)
    coefs=iv@X.T@Y
    rss=((Y-X@coefs)**2).sum(0)
    return coefs[k],np.sqrt((rss/df)*iv[k,k]),df

def fit_genotype(y,stage):
    sub=BIO.stage.eq(stage)
    ys=y[sub]
    meta=BIO[sub]
    cov=[np.ones(8),meta.condition.eq("mutant"),meta.sex.eq("male")]
    if stage=="adult":
        cov.append(meta.batch.eq(2))
    X=np.column_stack(cov)
    b,se,df=adjust_ols(ys,X,1)
    assert np.allclose(b,ys[4:].mean(0)-ys[:4].mean(0))
    return b,se,df

def sample_stats(y):
    """Separate variance for the two library sets. Satterthwaite df on their direct contrast."""
    early=fit_genotype(y,"P12")
    adult=fit_genotype(y,"adult")
    b1,s1,d1=early
    b2,s2,d2=adult
    var=s1**2+s2**2
    nr=var**2/(s1**4/d1+s2**4/d2)
    return [early,adult,(b2-b1,np.sqrt(var),nr)]

def intervals(y):
    out=[]
    for label,(b,se,df) in zip(CONTRASTS,sample_stats(y)):
        half=stats.t.ppf(.975,df)*se
        out.append((label,b,se,df,b-half,b+half))
    return out

def subsets(meta,n):
    primary=meta.clean&meta.clean_2k&(n[:,0]>0)&(n[:,2]>0)
    dense=primary&(n[:,0]>=3)&(n[:,2]>=6)
    distant=primary&(meta.tss_dist>2000)&(~meta.cgi)
    yield "primary",primary
    yield "more_CpGs",dense
    yield "distal",distant
    yield "distal_no_ctcf",distant&~meta.ctcf_peak&~meta.ctcf_motif
    yield "proximal",primary&(meta.tss_dist<=2000)
    yield "marked_enhancer",primary&meta.wt_active_enh
    yield "outside_genes",primary&~meta.protein_body
    yield "inside_genes",primary&meta.protein_body
    yield "CpG_island",primary&meta.cgi
    yield "no_chr6_8",primary&~meta.chrom.isin(["chr6","chr8"])
    for sign in ["loss","gain"]:
        yield "abs_Fold_0.5_"+sign,primary&meta.Fold.abs().ge(.5)&meta.direction.eq(sign)

def nonoverlap(meta):
    """Nearest tested center farther than 4 kb, removing overlap even with nondifferential neighbors."""
    out=np.zeros(len(meta),bool)
    for chrom,idx in meta.groupby("chrom").indices.items():
        order=idx[np.argsort(meta.center.to_numpy()[idx])]
        dx=np.diff(meta.center.to_numpy()[order])
        out[order]=(np.r_[np.inf,dx]>4000) & (np.r_[dx,np.inf]>4000)
    return out

def first_pass():
    out=[]
    for name in ASSAYS:
        for w in ["core","near","body","local"]:
            x=fetch(name,w)
            for label,g in x.groupby("direction"):
                h=g[g.clean & (g.ncg>0)]
                m=components(cgrates(h))*100
                means=group_means(m).mean(0)
                delta=describe(means)
                for j,mark in enumerate(MARKS):
                    rec={"assay":name,"window":w,"group":label,"mark":mark,"n":len(h),"n_all":len(g),"n_clean":int(g.clean.sum())}
                    rec.update(dict(zip(ALIAS,means[:,j])))
                    rec.update(dict(zip(CONTRASTS,delta[:,j])))
                    out.append(rec)
    write(pd.DataFrame(out),DIR/"first_pass.tsv")

def summary(name):
    m,n,p=extract_panel(name)
    m["isolated"]=nonoverlap(m)
    labels=["core","inner","flank"]
    for i,label in enumerate(labels):
        m["n_"+label]=n[:,i]
    m["selected"]=m.clean&m.clean_2k&(n[:,0]>0)&(n[:,2]>0)
    assert np.isfinite(p[m.selected][:,[0,2]]).all()
    np.savez_compressed(MATRIX/(name+".npz"),row=m.row.values,n=n,pp=p[:,:,:,:2].astype("f4"))
    m.to_parquet(MATRIX/(name+".parquet"),index=False)
    support=[];stats_rows=[];library=[];concordance=[];sample_cross=[]
    q0=m.selected.to_numpy()
    for direction,g in m.groupby("direction"):
        support.append(dict(assay=name,group=direction,valid_summit=len(g),clean=g.clean.sum(),clean_2k=(g.clean&g.clean_2k).sum(),
                            core_observed=(g.clean&g.n_core.gt(0)).sum(),selected=g.selected.sum(),
                            ncore=g.loc[g.selected,"n_core"].sum(),nflank=g.loc[g.selected,"n_flank"].sum()))
        for subset,keep in [*subsets(m,n), ("isolated",q0&m.isolated)]:
            pick=keep.to_numpy() if isinstance(keep,pd.Series) else keep
            idx=np.flatnonzero(pick&m.direction.eq(direction).to_numpy())
            if len(idx)<30:
                continue
            head=dict(assay=name,group=direction,subset=subset,n=len(idx))
            core,flank=p[idx,0],p[idx,2]
            core_delta,flank_delta=[describe(group_means(a))[:,1] for a in [core,flank]]
            core_delta=np.round(core_delta,7)
            flank_delta=np.round(flank_delta,7)
            for j,mark in enumerate(MARKS):
                a,b=core_delta[:,j],flank_delta[:,j]
                au=np.round(core[:,12:16,j]-core[:,8:12,j],7)
                bu=np.round(flank[:,12:16,j]-flank[:,8:12,j],7)
                av=(au[:,0]+au[:,2])/2;aw=(au[:,1]+au[:,3])/2
                bv=(bu[:,0]+bu[:,2])/2;bw=(bu[:,1]+bu[:,3])/2
                concordance.append({**head,"mark":mark,"core_up_flank_down":((a>0)&(b<0)).sum(),
                  "core_down_flank_up":((a<0)&(b>0)).sum(),"both_up":((a>0)&(b>0)).sum(),"both_down":((a<0)&(b<0)).sum(),
                  "opposed_both_batches_up_down":((av>0)&(aw>0)&(bv<0)&(bw<0)).sum(),
                  "opposed_both_batches_down_up":((av<0)&(aw<0)&(bv>0)&(bw>0)).sum(),
                  "core_greater":(a>b).sum(),"core_greater_both_batches":((av>bv)&(aw>bw)).sum(),
                  "core_smaller_both_batches":((av<bv)&(aw<bw)).sum(),
                  "core_mc_hmc_up":((core_delta[:,0]>0)&(core_delta[:,1]>0)).sum(),
                  "core_mc_hmc_down":((core_delta[:,0]<0)&(core_delta[:,1]<0)).sum()})
            for region,x in [("core",core),("flank",flank),("core_minus_flank",core-flank)]:
                z=x.mean(0)
                assert np.isfinite(z).all()
                age_est=group_means(z)
                for j,mark in enumerate(MARKS):
                    spec={**head,"region":region,"mark":mark}
                    base=dict(zip(ALIAS,age_est[:,j]))
                    b1,b2=z[[12,14],j].mean()-z[[8,10],j].mean(),z[[13,15],j].mean()-z[[9,11],j].mean()
                    pair=z[12:16,j,None]-z[None,8:12,j]
                    sample_cross.append({**spec,"batch1":b1,"batch2":b2,"minimum_pair":pair.min(),"maximum_pair":pair.max(),
                        "n_positive_pairs":(pair>0).sum(),"n_negative_pairs":(pair<0).sum()})
                    for label,b,se,df,lo,hi in intervals(z[:,j]):
                        stats_rows.append({**spec,**base,"effect":label,"delta":b,"se":se,"df":df,"lo":lo,"hi":hi})
                    if subset=="primary":
                        for s in BIO.itertuples():
                            library.append({**spec,"sample_id":s.sample_id,"stage":s.stage,"condition":s.condition,"value":z[s.Index,j]})
    if name=="atac":
        y=pd.DataFrame(stats_rows)
        print(y.query("subset=='primary' and effect=='adult' and group!='other'")[["group","n","region","mark","adult_ctrl","adult_mut","delta","lo","hi"]].round(4).to_string(index=False),flush=True)
    return support,stats_rows,library,concordance,sample_cross

def main():
    first_pass()
    data=[summary(a) for a in ASSAYS]
    for i,key in enumerate(["support","estimates","libraries","signs","sample_pairs"]):
        x=pd.DataFrame([r for z in data for r in z[i]])
        print(key,len(x),flush=True)
        write(x,DIR/("paired_"+key+".tsv"))

if __name__=="__main__":
    main()
