# reviews/synthesis_gene_check/code/site_tests.py
"""Evaluate paired geography, count recurrence and relate 5hmCG share to nuclear RNA."""
from inputs import (np, pd, AUTO, KEY, D, RNA, OUT, R, CORE, register, report_inputs, read, save)
from decomposition import metrics, ranks, student

def decode(z,prefix=""):
    return [z[[prefix+k+str(i) for i in range(8)]].values for k in ("M","H","T")]

def collect(d):
    arms=[d[d.arm.eq(k)].set_index("gene").sort_index() for k in ["inside","rest"]]
    assert arms[0].index.equals(arms[1].index)
    return arms

def intervals(x, chromosomes):
    m = np.mean(x)
    a = np.array([x[chromosomes!=c].mean() for c in AUTO])
    h = student.ppf(.975,18)*np.sqrt(18/19*np.sum((a-a.mean())**2))
    return dict(mean=m,ge_lo=m-h,ge_hi=m+h)

def direct_check(regions):
    other = pd.read_parquet(register(D/"paired_genes.parquet"))
    summary=[]
    for (test,fold),g in regions.groupby(["test","fold"]):
        if test=="all_gains":
            continue
        j = {"all":[0,1,2,3],"1":[0,2],"2":[1,3]}[fold]
        f = other[(other.test==test)&(other.fold==fold)].set_index(["gene","arm"]).sort_index()
        q = g.set_index(["gene","arm"]).sort_index()
        assert f.index.equals(q.index)
        assert np.array_equal(q.sites,f.den)
        X = decode(q)
        pieces = metrics(*X)
        expected = {k:v[:,j].mean(1) for k,v in pieces.items() if not k.startswith("H_")}
        for idx,key in enumerate(["M","H","T"]):
            expected["control_"+key] = X[idx][:,j].mean(1)
        for key,v in expected.items():
            if key=="control_M" and key not in f.columns:
                continue
            ref = f[key].values
            np.testing.assert_allclose(v,ref,atol=3e-5,rtol=1.e-6,equal_nan=True)
            ok = np.isfinite(v)
            summary.append(dict(test=test,fold=fold,metric=key,
                                arms=len(v),compared=ok.sum(),max_abs=np.max(np.abs(ref[ok]-v[ok]))))
    review = pd.DataFrame(summary)
    print("paired estimates compared",review.compared.sum(),"maximum absolute difference",review.max_abs.max())
    save(review,"site_checks.tsv")

def grouped_effects(regions):
    result = []
    primary = collect(regions[regions.test=="all"])
    per_gene_counts=[]
    for (test,fold),g in regions.groupby(["test","fold"]):
        ins,rest = collect(g)
        j = {"all":[0,1,2,3],"1":[0,2],"2":[1,3]}[fold]
        both = np.ones(len(ins),bool)
        specifications = [("all",both,ins,rest,"")]
        if test in ["all","THearly","body","outside_ATAC","versus_below","ATAC"]:
            # Restrict all summaries to genes with positive typed fractions in every evaluated pool.
            typed = [np.isfinite(metrics(*decode(x))["F"][:,j]).all(1) for x in (ins,rest)]
            defined = typed[0]&typed[1]
            specifications.append(("defined",defined,ins,rest,""))
        if test=="all":
            typed100 = ((ins.min_typed>=100)&(rest.min_typed>=100)).to_numpy()
            specifications.extend([
                ("min100",typed100,ins,rest,""),
                ("sites25",((ins.sites>=25)&(rest.sites>=25)).to_numpy(),ins,rest,""),
                ("read_weighted",both,ins,rest,"read_"),
                ("forward",ins.strand.eq("+").to_numpy(),ins,rest,""),
                ("reverse",ins.strand.eq("-").to_numpy(),ins,rest,"")])
        if test in ["THearly","body","versus_below","ATAC"]:
            # Re-examine the same genes using all CGs on either side before applying the restriction.
            specifications.append(("same_gene_unrestricted",both,primary[0].loc[ins.index],primary[1].loc[ins.index],""))
        for subset,mask,aa,bb,prefix in specifications:
            def values(z):
                M,H,T=decode(z,prefix)
                e=metrics(M,H,T)
                e.update(dict(control_T=T[:,:4],control_H=H[:,:4]))
                if not prefix:
                    Y=metrics(*decode(z,"P"))
                    e.update({"P12_"+k:Y[k] for k in ["H","T","M"]})
                    e["P12_control_T"]=decode(z,"P")[2][:,:4]
                    e["P12_control_H"]=decode(z,"P")[1][:,:4]
                return {k:t[mask][:,j] for k,t in e.items() if np.isfinite(t[mask][:,j]).all()}
            x,y=values(aa),values(bb)
            chrom = aa.chrom.values[mask]
            for k in sorted(set(x)&set(y)):
                for where,a in [("inside",x[k]),("rest",y[k]),("difference",x[k]-y[k])]:
                    mean = a.mean(0)
                    u = a.mean(1)
                    row=dict(test=test,fold=fold,subset=subset,arm=where,n=len(u),metric=k,median=np.median(u),
                             positive=np.sum(u>0),negative=np.sum(u<0),**intervals(u,chrom))
                    if not k.startswith("P12") and "control" not in k:
                        h = student.ppf(.975,len(mean)-1)*mean.std(ddof=1)/np.sqrt(len(mean))
                        row.update(dict(pool_lo=mean.mean()-h,pool_hi=mean.mean()+h))
                        row.update({["F1","F2","M1","M2"][i]:m for i,m in zip(j,mean,strict=True)})
                    result.append(row)
            if "F" in x and "F" in y:
                a,b = x["H"].mean(1),y["H"].mean(1)
                s,t = x["F"].mean(1),y["F"].mean(1)
                per_gene_counts.append(dict(test=test,fold=fold,subset=subset,n=len(a),
                                Hup_Fdown_inside=((a>0)&(s<0)).sum(),
                                Hdown_Fdown_rest=((b<0)&(t<0)).sum(),
                                Hup_down=((a>0)&(b<0)).sum(),
                                Hup_down_Fdown_both=((a>0)&(b<0)&(s<0)&(t<0)).sum(),
                                Hdown_up=((a<0)&(b>0)).sum(),
                                Hdown_up_Fdown_both=((a<0)&(b>0)&(s<0)&(t<0)).sum()))
    df=pd.DataFrame(result)
    save(df,"geography.tsv")
    save(pd.DataFrame(per_gene_counts),"same_gene_share.tsv")
    print(df[(df.test.isin(["all","body","THearly","all_gains"]))&df.metric.eq("H")].pivot(
            index=["test","fold","subset","n"],columns="arm",values="mean").to_string())

def recurrence(regions):
    summary=[]
    for test in ["all","body","outside_ATAC","versus_below","ATAC"]:
        a,b=collect(regions[regions.test==test])
        x,y=[metrics(*decode(z)) for z in [a,b]]
        for subset,mask in [
                ("all",np.ones(len(a),bool)),
                ("min100",((a.min_typed>=100)&(b.min_typed>=100)).to_numpy()),
                ("sites25",((a.sites>=25)&(b.sites>=25)).to_numpy())]:
            n=mask.sum()
            if n==0: continue
            for assess,variants in [("all",[[0,1,2,3]]),("batch1",[[0,2]]),("batch2",[[1,3]]),
                                    ("both_batches",[[0,2],[1,3]]), ("all_four",[[0],[1],[2],[3]])]:
                def passes(z,sign,key):
                    return np.logical_and.reduce([sign*z[key][mask][:,q].mean(1)>1e-10 for q in variants])
                for label, sign in [("up_down",1),("down_up",-1)]:
                    i,j = passes(x,sign,"H"),passes(y,-sign,"H")
                    M = passes(x,1,"M")&passes(y,1,"M")
                    share = passes(x,-1,"F")&passes(y,-1,"F")
                    F_ok = np.isfinite(x["F"][mask]).all(1)&np.isfinite(y["F"][mask]).all(1)
                    summary.append(dict(test=test,subset=subset,assess=assess,order=label,n=n,inside=i.sum(),rest=j.sum(),
                                     joint=(i&j).sum(),product_marginal=i.mean()*j.mean()*n,
                                     both_M_up=(i&j&M).sum(),F_ok=F_ok.sum(),F_down_both=(i&j&share&F_ok).sum()))
    t=pd.DataFrame(summary)
    print(t[t.test.eq("all") & t.subset.eq("all")].to_string(index=False))
    save(t,"recurrence.tsv")

def rna_and_dependence(regions):
    g=read(CORE/"genes.tsv.gz").set_index("gene_id")
    r=read(RNA)
    r=r.loc[r.in_model].set_index("gene_id")
    rows=[]
    for test in ["all","body"]:
        a,b=collect(regions[regions.test==test])
        d = r.reindex(a.gene_id)
        verified = d.log2FoldChange.notna().values
        assert np.array_equal(g.loc[d.index[verified],KEY].values,d.loc[verified,KEY].values)
        A,B = [metrics(*decode(z)) for z in (a,b)]
        good = np.isfinite(A["F"]).all(1)&np.isfinite(B["F"]).all(1)
        high = (a.min_typed.ge(100)&b.min_typed.ge(100)).values
        count = (a.sites.ge(25)&b.sites.ge(25)).values
        for group,subset in [("defined",good),("min100",high),("sites25",count&good)]:
            for key in ["F","H","M","T"]:
                for model in ["DNA","RNA"]:
                    ok = subset if model=="DNA" else subset&verified
                    x=A[key][ok]
                    y=B[key][ok]
                    rna=d.log2FoldChange.values[ok]
                    chrom=a.chrom.values[ok]
                    def calc(mask):
                        u,v=x[mask],y[mask]
                        left = u.mean(1)
                        right = v.mean(1)
                        if model=="RNA":
                            w=rna[mask]
                            i,j=ranks(left,w),ranks(right,w)
                            return dict(RNA_inside=i,RNA_rest=j,RNA_rho_difference=i-j,RNA_vs_within_gene_gap=ranks(left-right,w))
                        first=u[:,::2].mean(1)
                        second=u[:,1::2].mean(1)
                        first_b=v[:,::2].mean(1)
                        second_b=v[:,1::2].mean(1)
                        # Rank correlations and cross-batch moments are descriptive and assay-dependent.
                        direct_i=np.cov(first,second,ddof=0)[0,1]
                        direct_r=np.cov(first_b,second_b,ddof=0)[0,1]
                        shared=.5*(np.cov(first,second_b,ddof=0)[0,1]+np.cov(first_b,second,ddof=0)[0,1])
                        return dict(inside_rest_all=ranks(left,right),inside_rest_B1_B2=ranks(first,second_b),
                                inside_rest_B2_B1=ranks(second,first_b),inside_B1_B2=ranks(first,second),
                                rest_B1_B2=ranks(first_b,second_b),
                                cov_inside=direct_i,cov_rest=direct_r,cov_shared=shared)
                    stats=calc(np.ones(ok.sum(),bool))
                    each=pd.DataFrame([calc(chrom!=c) for c in AUTO])
                    for tag,estimate in stats.items():
                        half=student.ppf(.975,18)*np.sqrt(18)*each[tag].std(ddof=0)
                        rows.append(dict(test=test,subset=group,n=int(ok.sum()),metric=key,comparison=tag,
                                         estimate=estimate,genome_lower=estimate-half,genome_upper=estimate+half))
    f=pd.DataFrame(rows)
    print(f[(f.test=="all")&(f.subset=="defined")&f.metric.eq("F")].to_string(index=False))
    save(f,"association.tsv")

def main():
    d=pd.read_parquet(register(OUT/"direct_regions.parquet"))
    direct_check(d)
    grouped_effects(d)
    recurrence(d)
    rna_and_dependence(d)
    report_inputs("sites")

if __name__=="__main__": main()
