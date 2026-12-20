# reviews/synthesis_gene_check/code/mirror_test.py
"""Rank associations with exchange of distance-matched response measurements."""
from inputs import np, pd, AUTO, CORE, RNA, OUT, register, read, report_inputs, save
from decomposition import metrics, student, rankdata

ARMS=["anchor","same","neighbor"]
RNA_KEYS=["tpm_focal","tpm_other"]
CORE_KEYS=RNA_KEYS+["size_focal","size_other","n_anchor","n_pairs","mean_radius"]+[
    tag+"_"+cov for tag in ARMS for cov in ["P12_T","P12_H","tss_bp","atac"]]

def link_controls(t):
    v10=read(RNA).set_index("gene_id_unversioned")
    assert v10.index.is_unique
    cols=read(RNA.parent/"public_rnaseq_biology.tsv").query("stage=='adult' and condition=='ctrl'").accession.tolist()
    assert len(cols)==7
    rna=read(RNA.parent/"salmon_all_gene_tpm.tsv").set_index("gene_id")[cols]
    core=read(CORE/"genes.tsv.gz")
    assert not core.ensembl.duplicated().any()
    q=pd.read_parquet(register(OUT/"direct_regions.parquet"))
    original=set(q.gene[q.test=="all"])
    t["both_measured"]=t.other.isin(original)
    for group in ("focal","other"):
        t["size_"+group]=t[group+"_end"]-t[group+"_start"]
        r=v10.reindex(t[group+"_gene_id"].str.split(".").str[0]).reset_index(drop=True)
        matched=(r.chrom==t.chrom)&(r.strand==t[group+"_strand"])&r.biotype.eq("protein_coding")
        overlap=np.minimum(r.end,t[group+"_end"])-np.maximum(r.start,t[group+"_start"])
        matched&=overlap>=.8*np.maximum(r.end-r.start,t["size_"+group])
        t["v10_"+group]=r.gene_id.where(matched)
        t["tpm_"+group]=np.log2(1+rna.mean(axis=1).reindex(t["v10_"+group]).values)
        t["lfc_"+group]=r.log2FoldChange.where(matched&r.in_model)
        ok=t[group+"_log2tpm"].notna()&t["tpm_"+group].notna()
        np.testing.assert_allclose(t.loc[ok,group+"_log2tpm"],t.loc[ok,"tpm_"+group])
    return t

def prepare():
    t=pd.read_parquet(register(OUT/"direct_mirror.parquet")).reset_index(drop=True)
    t=link_controls(t)
    changes={}
    for tag in ARMS:
        def field(k):
            return t[[f"{tag}_{k}{j}" for j in range(16)]].values
        X=[field(k) for k in ("M","H","T")]
        for k in ["H","T"]:
            t[f"{tag}_P12_{k}"]=field(k)[:,:4].mean(1)
            t[f"{tag}_Fctrl_{k}"]=field(k)[:,8:10].mean(1)
            t[f"{tag}_Mctrl_{k}"]=field(k)[:,10:12].mean(1)
        changes[tag]=metrics(*[x[:,8:] for x in X])
    t["all_defined"]=np.logical_and.reduce([np.isfinite(changes[tag]["F"]).all(1) for tag in ARMS])
    t["close_RNA"]=abs(t.tpm_focal-t.tpm_other)<=2
    t["strict"]=t.focal_log2tpm.notna()&t.other_log2tpm.notna()
    t["RNA_ok"]=t[RNA_KEYS].notna().all(axis=1)
    t["both_lfc"]=t[["lfc_focal","lfc_other"]].notna().all(axis=1)
    t["n25"]=t.n_pairs.ge(25)&t.n_anchor.ge(25)
    print(t.query("all_defined")[["close_RNA","strict","RNA_ok","both_measured","both_lfc","n25"]].sum())
    save(t[["chrom","peak","focal_gene_id","other_gene_id","v10_focal","v10_other","lfc_focal","lfc_other",
            "both_measured","RNA_ok","strict","close_RNA","both_lfc","n25","all_defined","max_error","mean_error"]+
            CORE_KEYS],"mirror_covariates.tsv")
    return t,changes

def compare(variables):
    # Estimate marginal or partial Spearman correlations on the same observations.
    x=rankdata(variables,axis=0)
    x=x-x.mean(axis=0)
    if x.shape[1]>3:
        A=x[:,3:]
        x=x[:,:3] - A@np.linalg.lstsq(A,x[:,:3],rcond=None)[0]
    u,v=np.corrcoef(x,rowvar=False)[0,1:3]
    return np.array([u,v,u-v])

def fit(t,mask,predictor,outcomes,covs):
    xy=np.column_stack([predictor,*outcomes])
    if covs:
        xy=np.column_stack([xy,t[covs].to_numpy(float)])
    z=xy[mask]
    assert np.isfinite(z).all()
    c=t.chrom.values[mask]
    average=compare(z)
    omitted=np.stack([compare(z[c!=k]) for k in AUTO])
    h=student.ppf(.975,18)*np.sqrt(18)*omitted.std(0)
    out={k:v for k,v in zip(["same","neighbor","gap"],average,strict=True)}
    out.update(dict(genome_lo=average[2]-h[2],genome_hi=average[2]+h[2],
                    same_lo=average[0]-h[0],same_hi=average[0]+h[0],
                    neighbor_lo=average[1]-h[1],neighbor_hi=average[1]+h[1]))
    return out

def main():
    t,changes=prepare()
    base=t.all_defined
    c = base & t.RNA_ok
    q = c & t.both_lfc
    masks=[
        ("valid",base,[]),("n25",base&t.n25,[]),("both_measured",base&t.both_measured,[]),
        ("control_RNA",c,[]),("control_RNA_partial",c,RNA_KEYS),
        ("all_controls_partial",c,CORE_KEYS),
        ("strict_versions",c&t.strict,CORE_KEYS),
        ("close_expression",c&t.close_RNA,[]),
        ("close_expression_partial",c&t.close_RNA,CORE_KEYS),
        ("both_RNA_changes",q,[]),("RNA_change_partial",q,CORE_KEYS+["lfc_focal","lfc_other"])]
    rows=[]
    for k in ["F","H","T","M"]:
        for fold,x,y in [("B1_B2",[0,2],[1,3]),("B2_B1",[1,3],[0,2])]:
            start=changes["anchor"][k][:,x].mean(1)
            outcome=[changes[tag][k][:,y].mean(1) for tag in ARMS[1:]]
            for lab,mask,covs in masks:
                rows.append(dict(metric=k,split=fold,model=lab,n=int(mask.sum()),
                            **fit(t,mask,start,outcome,covs)))
            # Independently measured controls of the other sex characterize baseline chemistry.
            for j,ctrl in enumerate(["Mctrl","Fctrl"]):
                vec=changes["anchor"][k][:,x[j]]
                pair=[changes[tag][k][:,y[j]] for tag in ARMS[1:]]
                rows.append(dict(metric=k,split=fold,model="before_"+ctrl,n=int(c.sum()),
                                 **fit(t,c,vec,pair,CORE_KEYS)))
                covs=CORE_KEYS+[tag+"_"+ctrl+"_"+f for tag in ARMS for f in ["H","T"]]
                rows.append(dict(metric=k,split=fold,model="condition_"+ctrl,n=int(c.sum()),
                                 **fit(t,c,vec,pair,covs)))
        if k=="F":
            # Same versus other gene change in RNA for the anchor DNA outcome.
            vec=changes["anchor"][k].mean(1)
            pair=[t.lfc_focal,t.lfc_other]
            for lab,covs in [("RNA",[]),("RNA_partial",CORE_KEYS)]:
                rows.append(dict(metric=k,split="anchor_vs_RNA",model=lab,n=int(q.sum()),**fit(t,q,vec,pair,covs)))
    out=pd.DataFrame(rows)
    save(out,"mirror_test.tsv")
    print(out[out.metric=="F"].round(4).to_string(index=False))
    print(out[out.model.isin(["valid","all_controls_partial"])].round(4).to_string(index=False))
    report_inputs("mirror_test")
if __name__=="__main__": main()
