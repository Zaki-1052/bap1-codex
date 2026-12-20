# reviews/synthesis_gene_check/code/neighbors.py
"""Distinguish correlation between gene regions from correlation between nearby genes."""
from inputs import np, pd, AUTO, CORE, RNA, OUT, register, read, report_inputs, save
from site_tests import collect, decode, intervals
from decomposition import metrics, ranks, student

def pairs(genes):
    # Enumerate all eligible pairs within 1 Mb and select in order of midpoint distance.
    mid = .5*(genes.start+genes.end)
    choices = []
    for c in AUTO:
        loci = mid[genes.chrom.eq(c)].sort_values()
        coord = loci.to_numpy()
        order = loci.index.to_numpy()
        for i,left in enumerate(coord):
            stop = np.searchsorted(coord,left+1_000_000,side="right")
            for j in range(i+1,stop):
                choices.append((coord[j]-left, order[i], order[j], c))
    seen=set()
    keep=[]
    for dist,i,j,c in sorted(choices):
        if i in seen or j in seen:
            continue
        keep.append([c,dist,i,j])
        seen.update([i,j])
    match=pd.DataFrame(keep,columns=["chrom","mid_dist","left","right"])
    assert len(set(match.left)|set(match.right))==2*len(match)
    assert (match.mid_dist>0).all() and (match.mid_dist<=1.e6).all()
    return match

def estimate(x,y,p,select):
    left=p.left.to_numpy()[select]
    right=p.right.to_numpy()[select]
    i = np.r_[left,right]
    j = np.r_[right,left]
    a = ranks(x[i],y[i])
    b = ranks(x[i],y[j])
    d = ranks(x[left]-x[right],y[left]-y[right])
    return np.asarray([a,b,a-b,d])

def pair_table(test,z,genes,r):
    a,b=collect(z)
    A,B=[metrics(*decode(d)) for d in (a,b)]
    ok = np.isfinite(A["F"]).all(1) & np.isfinite(B["F"]).all(1)
    ann=genes.loc[a.gene_id].reset_index()
    logfc = r.reindex(ann.gene_id).log2FoldChange.values
    out=[]
    ids=[]
    for sub,mask in [("defined",ok),("RNA",ok&np.isfinite(logfc))]:
        p=pairs(ann[mask])
        assert (ann.loc[p.left,"end"].values<=ann.loc[p.right,"start"].values).all()
        paired=p.assign(test=test,subset=sub,left_id=ann.loc[p.left,"gene_id"].values,
                        right_id=ann.loc[p.right,"gene_id"].values)
        ids.append(paired.drop(columns=["left","right"]))
        for k in ["F","M","H","T"]:
            x,y=A[k], B[k]
            values = [("B1_inside_B2_rest",x[:,::2].mean(1), y[:,1::2].mean(1)),
                      ("B2_inside_B1_rest",x[:,1::2].mean(1), y[:,::2].mean(1))]
            if sub=="RNA":
                values = [("RNA_inside",logfc,x.mean(1)),("RNA_rest",logfc,y.mean(1))]
            for model,v,w in values:
                observed = estimate(v,w,p,np.ones(len(p),bool))
                omits = np.array([estimate(v,w,p,(p.chrom!=c).values) for c in AUTO])
                h = student.ppf(.975,18)*np.sqrt(18)*omits.std(0)
                for j,kind in enumerate(["same","swapped","excess","within_pair"]):
                    out.append(dict(test=test,subset=sub,n_genes=int(mask.sum()),n_pairs=len(p),
                                    median_kb=p.mid_dist.median()/1000,metric=k,comparison=model,
                                    measure=kind,estimate=observed[j],genome_lo=observed[j]-h[j],genome_hi=observed[j]+h[j]))
    return pd.concat(ids), pd.DataFrame(out)

def development(test,d):
    a,b=collect(d)
    rows=[]
    for label in ["M","H","T"]:
        early=[]
        adult=[]
        for prefix,store in [("P",early),("",adult)]:
            for z in (a,b):
                m=metrics(*decode(z,prefix))[label]
                store.append(m)
        for where,p,q in [("inside",early[0],adult[0]), ("rest",early[1],adult[1]),
                          ("difference",early[0]-early[1],adult[0]-adult[1])]:
            p_bins=p.mean(0)
            q_bins=q.mean(0)
            va, vb=p_bins.var(ddof=1)/4, q_bins.var(ddof=1)/4
            df=(va+vb)**2/(va*va/3+vb*vb/3)
            for name,mean,vals,se,dof in [
                    ("P12",p_bins.mean(),p.mean(1),np.sqrt(va),3),
                    ("adult",q_bins.mean(),q.mean(1),np.sqrt(vb),3),
                    ("interaction",q_bins.mean()-p_bins.mean(),q.mean(1)-p.mean(1),np.sqrt(va+vb),df)]:
                half=student.ppf(.975,dof)*se
                res=dict(test=test,n=len(a),metric=label,where=where,stage=name,
                         pool_lo=mean-half,pool_hi=mean+half,pool_df=dof,
                         **intervals(vals,a.chrom.to_numpy()))
                if name!="interaction":
                    res.update(dict(zip(["F1","F2","M1","M2"],p_bins if name=="P12" else q_bins,strict=True)))
                rows.append(res)
    return pd.DataFrame(rows)

def main():
    genes=read(CORE/"genes.tsv.gz").set_index("gene_id")
    r=read(RNA).query("in_model").set_index("gene_id")
    d=pd.read_parquet(register(OUT/"direct_regions.parquet"))
    match=[]
    check=[]
    time=[]
    for t in ["all","body"]:
        q=d[d.test==t]
        p,stats=pair_table(t,q,genes,r)
        match.append(p)
        check.append(stats)
        time.append(development(t,q))
    save(pd.concat(match),"neighbor_pairs.tsv")
    z=pd.concat(check)
    save(z,"neighbor_ranks.tsv")
    f=pd.concat(time)
    save(f,"development.tsv")
    print(z[z.metric=="F"].round(5).to_string(index=False))
    print(f.query("where=='difference'").round(5).to_string(index=False))
    report_inputs("neighbors")

if __name__=="__main__": main()
