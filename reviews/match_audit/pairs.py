# reviews/match_audit/pairs.py
"""Match windows one-to-one using only the two screening controls in each age."""
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.sparse import csr_matrix
from scipy.stats import t
from extract import A,D,LIB,S,W,digest,version


def profiles():
    f=A/"windows.parquet"
    digest(f)
    digest(S)
    z=pd.read_parquet(f,use_threads=False)
    with np.load(S) as x:
        site=x["site"]
        counts=x["counts"]
    den=counts[:,:,2]+counts[:,:,3]
    table=z.loc[np.unique(site),["flag_both","chrom","start","n","gc","gain11","gain12","gain21","gain22"]].copy()
    np.testing.assert_array_equal(table.n,np.bincount(site)[table.index])
    for name,index in [("T",2),("H",1)]:
        calls=100.*counts[:,:,index]/den
        means=pd.DataFrame(calls).groupby(site).mean()
        table[[f"{name}{j}" for j in range(16)]]=means
    f=W/"acquisition/full_panel.parquet"
    digest(f)
    external=pd.read_parquet(f,columns=["chrom","start","external_n","W7","T7"],
                             use_threads=False).loc[table.index]
    for k in ["chrom","start"]:np.testing.assert_array_equal(external[k],table[k])
    return table.join(external.drop(columns=["chrom","start"]).rename(columns={"T7":"He_TAB7","W7":"He_WGBS7"}))


def design(z,e,a):
    """Sex-balanced screening pair. All evaluation pools are disjoint from the screen."""
    x=z[z[f"gain{e}{a}"]].copy()
    for age,key in [("P12",e),("adult",a)]:
        control=LIB.stage.eq(age)&LIB.condition.eq("control")
        screen=LIB.sample_id.str.endswith("-"+str(key)) if age=="P12" else LIB.batch.eq(key)
        ref=LIB.offset[control&screen].tolist()
        held=LIB.offset[control&~screen].tolist()
        assert len(ref)==len(held)==2
        for name in ["T","H"]:
            x[age+name]=x[[f"{name}{j}" for j in ref]].mean(1)
            x[f"{age}{name}_check"]=x[[f"{name}{j}" for j in held]].mean(1)
        for sex,j in zip(["F","M"],held):
            assert LIB.sex[j][0].upper()==sex and LIB.sex[j+4]==LIB.sex[j] and LIB.condition[j+4]=="mutant"
            x[f"{age}_{sex}"]=x[f"T{j+4}"]-x[f"T{j}"]
    assert (x.adultT-x.P12T>=20-1e-5).all()
    return x


def pair(x,mode):
    """Maximum cardinality precedes minimum total squared scaled distance."""
    labels=["P12T","adultT","P12H","adultH"]
    values=x[labels].to_numpy()/5
    if mode=="with_gc_n":
        values=np.column_stack((values,x.gc/25,np.log(x.n)/np.log(1.5)))
    if mode=="with_He7":
        values=np.column_stack((values,x.He_WGBS7/5,x.He_TAB7/5))
    assert np.isfinite(values).all()
    kr=x.flag_both.to_numpy()
    a,b=values[kr],values[~kr]
    allowed=cdist(a,b,"chebyshev")<=1+1.e-10
    allowed &= np.abs(x.start.to_numpy()[kr,None]-x.start.to_numpy()[None,~kr])>=1000
    cost=cdist(a,b,"sqeuclidean")
    # Every legal edge costs at most d, so one unmatched row costs more
    # than the cost of all legal edges in any feasible assignment.
    penalty=(1+len(a))*values.shape[1]+1
    full=np.column_stack((np.where(allowed,cost,2*penalty),np.full((len(a),len(a)),penalty)))
    rows,cols=linear_sum_assignment(full)
    ok=cols<len(b)
    i,j=rows[ok],cols[ok]
    assert allowed[i,j].all()
    assert len(i)==np.sum(maximum_bipartite_matching(csr_matrix(allowed))>=0)
    return pd.DataFrame(dict(KR=x.index.to_numpy()[kr][i],Ac=x.index.to_numpy()[~kr][j],
                             distance=np.sqrt(cost[i,j])))


def counts(x,pairs):
    left=x.loc[pairs.KR]
    right=x.loc[pairs.Ac]
    assert left.index.is_unique and right.index.is_unique
    assert left.flag_both.all() and not right.flag_both.any()
    assert (left.chrom.to_numpy()==right.chrom.to_numpy()).all()
    assert (abs(left.start.to_numpy()-right.start.to_numpy())>=1000).all()
    summary={}
    for key in ["P12T","P12H","adultT","adultH","P12T_check","P12H_check","adultT_check","adultH_check"]:
        d=left[key].to_numpy()-right[key].to_numpy()
        if not key.endswith("_check"):assert np.abs(d).max()<=5.000001
        summary[key]=d
        summary[key+"_abs"]=abs(d)
    for age in ["P12","adult","interaction"]:
        def effects(z):
            young=z[["P12_F","P12_M"]].to_numpy()
            adult=z[["adult_F","adult_M"]].to_numpy()
            return dict(P12=young,adult=adult,interaction=adult-young)[age]
        kr,ac=effects(left),effects(right)
        for label,outcome in [("KR",kr),("Ac",ac),("contrast",kr-ac)]:
            summary[f"{age}_{label}"]=outcome.mean(1)
            for k,sex in enumerate(["F","M"]):
                summary[f"{age}_{label}_{sex}"]=outcome[:,k]
        if age!="adult":continue
        # Every probability uses all matched pairs as its denominator.
        for threshold in [0,5]:
            for obs,l,r in [("average",kr.mean(1,keepdims=True),ac.mean(1,keepdims=True)),
                            ("both",kr,ac)]:
                for orientation,m in [("expected",1),("reverse",-1)]:
                    k=(m*l<-threshold-1.e-6).all(1)
                    a=(m*r>threshold+1.e-6).all(1)
                    lower=(m*(l-r)<-threshold-1.e-6).all(1)
                    for name,incidence in [("KR",k),("Ac",a),("joint",k&a),("order",lower)]:
                        summary[f"rate_{obs}_{orientation}_{threshold}_{name}"]=incidence.astype(int)
    return pd.DataFrame(summary).assign(chrom=left.chrom.to_numpy())


def main():
    version()
    print("scipy",scipy.__version__)
    digest(D/"extract.py")
    z=profiles()
    rows=[]
    out=[]
    summary=[]
    for mode in ["chemistry","with_gc_n","with_He7"]:
        leave=[]
        for e,a in [(1,1),(1,2),(2,1),(2,2)]:
            x=design(z,e,a)
            if mode=="with_He7":
                x=x.loc[x.external_n>=3]
            matched=pd.concat([pair(u,mode) for _,u in x.groupby("chrom",sort=False)],ignore_index=True)
            y=counts(x,matched)
            print(mode,e,a,len(matched),"pairs in",y.chrom.nunique(),"chromosomes")
            assert y.chrom.nunique()==19
            fields=list(y.drop(columns="chrom"))
            observed=y[fields].to_numpy(float)
            n=len(observed)
            total=observed.sum(0)
            by_chr=y.groupby("chrom")[fields].sum().to_numpy()
            removed=y.groupby("chrom").size().to_numpy()
            leave.append(np.vstack((total/n,(total-by_chr)/(n-removed[:,None]))))
            meta=dict(mode=mode,screen=f"{e}{a}",eligible_KR=x.flag_both.sum(),eligible_Ac=(~x.flag_both).sum(),pairs=n)
            for j,name in enumerate(fields):
                rows.append(dict(**meta,measure=name,value=total[j]/n,
                                 events=int(total[j]) if name.startswith("rate_") else None))
            out.append(matched.assign(mode=mode,screen=f"{e}{a}"))
        avg=np.mean(leave,axis=0)
        se=np.sqrt(18/19*np.sum((avg[1:]-avg[1:].mean(0))**2,axis=0))
        radius=t.ppf(.975,18)*se
        for j,name in enumerate(fields):
            summary.append(dict(mode=mode,measure=name,estimate=avg[0,j],lo=avg[0,j]-radius[j],hi=avg[0,j]+radius[j]))
    pd.concat(out).to_csv(D/"pairs.tsv.gz",sep="\t",index=False,float_format="%.8g",compression=dict(method="gzip",mtime=0))
    pd.DataFrame(rows).to_csv(D/"pair_assignments.tsv",sep="\t",index=False,na_rep="NA",float_format="%.10g")
    result=pd.DataFrame(summary)
    result.to_csv(D/"pair_results.tsv",sep="\t",index=False,float_format="%.10g")
    print(result.query("measure in ['adult_contrast','adult_KR','adult_Ac','rate_both_expected_0_joint','rate_both_expected_0_order']").to_string(index=False))

if __name__=="__main__":
    main()
