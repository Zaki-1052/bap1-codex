# reviews/synthesis_gene_check/code/decomposition.py
"""Independent review of count-based chemistry and nonoverlapping donor contrasts."""
import argparse
from inputs import (np,pd,KEY,AUTO,OUT,D,R,P,read,register,save,report_inputs,
                    dna_libraries,intervals)
from scipy.stats import rankdata, t as student

Z = R/"investigations/noncg/results"

def metrics(M,H,T):
    # Use the 5mCG share as the quantity of interest. For H the same composition term flips sign.
    S = M + H
    assert np.all(T>=S-1e-7)
    ratio = np.divide(M,S,where=S>0,out=np.full_like(S,np.nan))
    c,k = np.s_[:,:4], np.s_[:,4:]
    delta = {key:values[k]-values[c] for key,values in dict(M=M,H=H,T=T,S=S,F=100*(1-ratio)).items()}
    delta["amount"] = (ratio[c]+ratio[k])*(S[k]-S[c])/2
    delta["composition"] = (ratio[k]-ratio[c])*(S[k]+S[c])/2
    delta["H_amount"] = (1 - (ratio[c]+ratio[k])/2)*(S[k]-S[c])
    delta["H_composition"] = -delta["composition"]
    good = np.all(S>0, axis=1)
    for form,prefix in [("M",""),("H","H_")]:
        a = delta[prefix+"amount"]+delta[prefix+"composition"]
        np.testing.assert_allclose(a[good], delta[form][good], atol=1e-10)
    return delta

def ratio_summary(label, x, ids):
    def source(tag):
        return x[[s+"_"+tag for s in ids]].values
    depth = source("total_c")
    rates = [100*source(k)/depth for k in ["mc","hmc","modc"]]
    pieces = metrics(*rates)
    known = np.all(rates[0]+rates[1]>0,axis=1)
    n = len(x)
    groups = {"all":np.ones(n,bool),"all_clean":x.clean.to_numpy()}
    if label=="genes":
        size = (x.end-x.start).values
        groups["short"] = (size<10000)&x.clean.to_numpy()
        groups["long"] = (size>=50000)&x.clean.to_numpy()
        groups["long_clear"] = groups["long"]&x.iso.to_numpy()
    else:
        for m in ["Up","Down","Invariant"]:
            groups[m] = x.Annotation.eq("K119ub_"+m).values & x.clean.values
    summary = []
    saved = read(D/"composition.tsv")
    saved = saved[saved.unit==label].set_index(["group","metric"])
    splits = read(D/"composition_splits.tsv",dtype={"training":str})
    for key, inc in groups.items():
        ok = inc&known
        for k, delta in pieces.items():
            use = delta[ok]
            a,b = use[:,::2].mean(1),use[:,1::2].mean(1)
            means = use.mean(0)
            mean = means.mean()
            repeatable = np.dot(a,b)/len(a)
            row = dict(unit=label,group=key,before=int(inc.sum()),n=int(ok.sum()),metric=k,
                       mean=mean,batch_product=repeatable,F1=means[0],F2=means[1],M1=means[2],M2=means[3])
            if not k.startswith("H_"):
                ref = saved.loc[(key,k)]
                assert ref.n==ok.sum() and ref.before==inc.sum()
                np.testing.assert_allclose([mean,*means],ref[["mean","F1","F2","M1","M2"]].to_numpy(float),atol=1e-8,rtol=1e-9)
                if k!="F":
                    assert abs(repeatable-saved.loc[(key,"sq_"+k),"mean"]) < 1e-7
            summary.append(row)
        # Compare every selection on direction or minimum magnitude in the other split.
        s = splits[(splits.unit==label)&(splits.group==key)]
        for zz in s.itertuples():
            train = list(map(int,zz.training.split(",")))
            test = [k for k in range(4) if k not in train]
            i = ok & (pieces["M"][:,train].mean(1)>zz.minimum) & (pieces["H"][:,train].mean(1)<-zz.minimum)
            assert i.sum()==zz.n
            val = pieces[zz.metric][i][:,test].mean()
            assert abs(val-zz.mean)<1e-9
    print(label,len(summary),"decompositions and",len(splits[(splits.unit==label)&splits.group.isin(groups)]),"selection checks passed")
    return pd.DataFrame(summary), pieces, groups, known

def raw_ch(pools,deep):
    inputs = P/"emseq-repo/results"
    for sid in pools.em_sample:
        for ctx,sub in [("CH",""),("CA","ca")]:
            t = read(inputs/sub/"02_aggregate/aggregated"/f"{sid}_genebody_mch.tsv")
            ref = deep[deep.sample_id==sid].set_index("gene_id").loc[t.gene_id]
            for key in ["meth_reads","total_coverage","n_ch_sites"]:
                np.testing.assert_array_equal(t[key].values,ref[ctx+"_"+key].values)
    print("All CH and CA sample counts, depths and site totals agree with laboratory files.")

def ranks(x,y):
    a = rankdata(x)
    b = rankdata(y)
    a -= a.mean()
    b -= b.mean()
    return (a@b)/np.sqrt((a@a)*(b@b))

def independent_ca(genes, obs, match, pools, raw):
    ix = genes.loc[match,["gene_id",*KEY]].copy()
    assert len(ix)==3171
    gene_table = read(Z/"deep_gene.tsv.gz").rename(columns={"chr":"chrom"}).set_index("gene_id").loc[ix.gene_id]
    assert gene_table.analysis.all()
    np.testing.assert_array_equal(ix[KEY].values,gene_table[KEY].values)
    counts = read(Z/"deep_counts.tsv.gz")
    if raw:
        raw_ch(pools,counts)
    def by_sample(tag):
        return counts.pivot(index="gene_id",columns="sample_id",values=tag).loc[ix.gene_id,pools.em_sample].values
    A = 100*by_sample("CA_meth_reads")/by_sample("CA_total_coverage")
    assert np.all(np.isfinite(A))
    d = A[:,4:]-A[:,:4]
    np.testing.assert_allclose(d.mean(1),gene_table.CA_d_raw,atol=1e-10)
    m = read(Z/"deep_meta.tsv").set_index("sample_id").loc[pools.em_sample]
    design = np.c_[np.ones(8), m.genotype.eq("mut"),m.sex.eq("M"),m.lambda_ca_meth/m.lambda_ca_cov]
    beta = np.linalg.lstsq(design,A.T,rcond=None)[0][1]
    np.testing.assert_allclose(beta, gene_table.CA_d_ols_lambda,atol=1e-10)
    q=pd.read_parquet(register(Z/"combined_intervals.parquet"),filters=[("feature","=","gene")])
    contacts = q.rename(columns={"chr":"chrom"}).set_index(KEY).loc[ix.set_index(KEY).index]
    c = 100*(contacts.CAC_mut-contacts.CAC_ctrl)/contacts.CAC_n
    # All genotype contrasts in a two-sex or two-batch stratum have disjoint donors on the evaluation side.
    expt = [("female","male",[0,1]),("male","female",[2,3]), ("batch1","batch2",[0,2]), ("batch2","batch1",[1,3])]
    preds = [(src,ev,[j for j in range(4) if j not in tr],d[:,tr].mean(1)) for src,ev,tr in expt]
    preds += [(k,"all",[0,1,2,3],v) for k,v in [
        ("CA_d_raw",d.mean(1)),("CA_d_ols_lambda",beta),("CA_edger_logFC",gene_table.CA_edger_logFC.values),("CAC",c.values)]]
    ref = read(D/"gene_associations.tsv").query("genes=='isolated_long'").set_index(["predictor","CG_evaluation","metric"])
    chr_id = ix.chrom.to_numpy()
    rows=[]
    for src,test,hold,pred in preds:
        pair_deltas = {}
        for metric in ["M","H","T","F","amount","composition"]:
            y = obs[metric][match][:,hold].mean(1)
            rho = ranks(pred,y)
            z = ref.loc[(src,test,metric)]
            assert z.n==len(y)==3171 and abs(z.rho-rho)<1e-8, (metric,src,test,z.rho,rho)
            jk = np.array([ranks(pred[c!=chr_id],y[c!=chr_id]) for c in AUTO])
            pair_deltas[metric]=(rho,jk)
        for metric in ["F","M"]:
            a,b = pair_deltas["T"]
            c0,d0 = pair_deltas[metric]
            pair_deltas["T_minus_"+metric]=(a-c0,b-d0)
        for metric,(rho,omit) in pair_deltas.items():
            half = student.ppf(.975,18)*np.sqrt(18/19*((omit-omit.mean())**2).sum())
            rows.append(dict(source=src,evaluation=test,n=len(y),metric=metric,estimate=rho,
                             genome_lower=rho-half,genome_upper=rho+half))
    return pd.DataFrame(rows)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--raw",action="store_true",help="Read laboratory CH and CA aggregates in addition to the portable tables")
    args=p.parse_args()
    pools,_ = dna_libraries()
    g,p = intervals()
    g,p = [x.loc[x.eligible].copy() for x in (g,p)]
    a, obs, groups,known = ratio_summary("genes",g,pools["sample"].tolist())
    b, *_ = ratio_summary("peaks",p,pools["sample"].tolist())
    result = independent_ca(g, obs, groups["long_clear"]&known, pools, args.raw)
    print(result.query("metric in ['T','F','T_minus_F']").to_string(index=False))
    save(pd.concat([a,b]),"decomposition.tsv")
    save(result,"ca.tsv")
    report_inputs("decomposition_raw" if args.raw else "decomposition")

if __name__=="__main__":
    main()
