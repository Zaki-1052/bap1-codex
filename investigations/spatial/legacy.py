# investigations/spatial/legacy.py
"""Reconstruct the legacy peak, directional and gene comparisons and release per-library observations."""
from pathlib import Path
from scipy.stats import spearmanr, fisher_exact
from scipy.stats.contingency import odds_ratio
from common import *
from regions import source,sources,clean
import shutil
import json

HERE=Path(__file__).resolve().parent
ORIG=HERE/"earlier"
OUTDIR=HERE/"legacy"
KEY=["Chromosome","Start","End","Name","Annotation"]
MOD=["mc","hmc"]

def historical():
    project=E/"plots/visualizations"
    f=[project/"tables"/f"102_k119ub_{n}.tsv" for n in ["enrichment_fisher","peak_dmr_summary","quadrant_analysis"]]
    f+=[one(project/"102_k119ub_peak_methylation", f"102{k}*/*.pdf")
        for k in ["e","k_mc_vs_k119ub_scatter/.."] if k=="e"]
    f+=[project/"102_k119ub_peak_methylation/102k_mc_vs_k119ub_scatter/102k_mc_vs_k119ub_scatter.pdf",
        E/"viz_sections/section_102_k119ub_peak_methylation.R"]
    for path in f:
        shutil.copyfile(source(path),ORIG/path.name)
    for path,name in [(D/"scripts/viz_sections/_shared_config.R","adult"),(E/"viz_sections/_shared_config.R","early")]:
        source(path)
        shutil.copyfile(path,ORIG/(name+"_config.R"))

def load(stage,kind):
    location=(ADULT if stage=="adult" else EARLY)/"gencode.vM25.mouse.genes.annotation" if kind=="genes" else EARLY/f"k119ub_{stage.lower()}_peaks.annotation"
    s=qc_samples().query("stage==@stage")
    sid=s.sample_id.tolist()
    print(stage,kind,"sample order",sid)
    un=[]
    info={}
    for m in MOD:
        af=source(one(location,"DMR_*/DMR_"+m+"_*.bed"))
        bf=source(one(location,"Extract_*/Extract_"+m+"_regional-frac_*.tsv.gz"))
        for a,k in [(af,"dmr"),(bf,"extract")]:
            meta=source(one(a.parent,"modality_metadata*.json"))
            info[k]=json.loads(meta.read_text())["command"]
        y=read(af,dtype={"Chromosome":str})
        v=read(bf,dtype={"Chromosome":str})
        print("raw",m,len(y),len(v),"dup coords",y.duplicated(KEY).sum(),v.duplicated(KEY).sum())
        y=y.drop_duplicates()
        v=v.drop_duplicates()
        # A repeated P12 summit may have different category labels. Keep unique records for each label.
        assert not y.duplicated(KEY).any() and not v.duplicated(KEY).any()
        y=y[KEY+["num_contexts","mean_coverage","mod_difference","dmr_pvalue","dmr_qvalue","mean_mod_group_1","mean_mod_group_2"]].rename(
          columns={"mod_difference":m+"_delta","dmr_pvalue":m+"_p","dmr_qvalue":m+"_q","mean_mod_group_1":m+"_ctrl","mean_mod_group_2":m+"_mut"})
        assert np.allclose(y[m+"_mut"]-y[m+"_ctrl"],y[m+"_delta"])
        assert np.isfinite(y[m+"_delta"]).all() and (y[m+"_q"].between(0,1)).all()
        v=v.rename(columns={k+f"_num_{m}_region_frac":k+"_"+m for k in sid})
        a=y.merge(v,on=KEY,validate="one_to_one")
        assert len(a)==len(y)
        un.append(a)
    x=un[0].merge(un[1],on=KEY+["num_contexts","mean_coverage"],validate="one_to_one")
    assert len(x)==len(un[0])==len(un[1])
    x=x.rename(columns={"Chromosome":"chrom","Start":"start","End":"end","Name":"name"})
    x["chrom"]="chr"+x.chrom
    x["autosome"]=x.chrom.isin(AUTO)
    x["classified_sum_delta"]=x.mc_delta+x.hmc_delta
    x=clean(x)
    x["analysis"]=x.autosome&x.clean
    for m in MOD:
        for condition,cols in [("ctrl",sid[:4]),("mut",sid[4:])]:
            assert all(condition in k for k in cols)
            de=x[[i+"_"+m for i in cols]].mean(axis=1,skipna=False)-x[m+"_"+condition]
            print(m,condition,"fraction max group discrepancy in autosomes",abs(de[x.autosome]).max())
            assert de[x.autosome].notna().all() and abs(de[x.autosome]).max()<.000501
    (OUTDIR/f"{stage}_{kind}_commands.json").write_text(json.dumps(info,indent=2)+"\n")
    if kind=="peaks" and stage=="adult":
        p=read(source(M/"peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt"))
        p=p.rename(columns={"Peak_Chr":"chrom","Peak_Start":"start","Peak_End":"end"})
        x=x.merge(p[COLUMNS+["Fold","FDR","Conc_ctrl","Conc_mut"]],on=COLUMNS,validate="one_to_one")
        assert len(x)==len(un[0])
        assert np.array_equal(x.Annotation=="K119ub_Up",(x.Fold>0)&(x.FDR<.05))
        assert np.array_equal(x.Annotation=="K119ub_Down",(x.Fold<0)&(x.FDR<.05))
    return x

def gene_compare(x,stage):
    res=[]
    # Preserve the lab's separate min-q choice for repeated gene symbols and compare to a coordinate join.
    left=x.sort_values("mc_q",kind="stable").drop_duplicates("name").set_index("name").sort_index()
    right=x.sort_values("hmc_q",kind="stable").drop_duplicates("name").set_index("name").sort_index()
    assert left.index.equals(right.index)
    print("Gene symbols with discordant coords",(left[COLUMNS]!=right[COLUMNS]).any(axis=1).sum())
    for mode,a,b in [("legacy_symbol",left,right),("unique_intervals",x,x),("clean_autosomes",x[x.analysis],x[x.analysis])]:
        both=(a.mc_q<.05)&(b.hmc_q<.05)
        res.append(dict(stage=stage,mode=mode,n=len(a),n_mc=(a.mc_q<.05).sum(),n_hmc=(b.hmc_q<.05).sum(),both=both.sum(),
             m_gain_h_loss=((a.mc_delta>0)&(b.hmc_delta<0)&both).sum(),m_loss_h_gain=((a.mc_delta<0)&(b.hmc_delta>0)&both).sum(),
             median_dmc=a.mc_delta.median(),median_dhmc=b.hmc_delta.median()))
    return res

def peak_compare(x,stage):
    out=[];ors=[]
    for mode,df in [("legacy_intervals",x),("clean_autosomes",x[x.analysis])]:
        for m in [*MOD,"classified_sum"]:
            for label,r in df.groupby("Annotation"):
                u=r[m+"_delta"]
                rec=dict(stage=stage,mode=mode,mark=m,group=label,n=len(u),positive=(u>0).sum(),negative=(u<0).sum(),
                       zero=(u==0).sum(),mean=u.mean(),median=u.median(),p10=u.quantile(.1),p90=u.quantile(.9),
                       median_n_cg=r.num_contexts.median(),median_coverage=r.mean_coverage.median())
                if m in MOD:
                    rec["gain_q05"]=((u>0)&(r[m+"_q"]<.05)).sum()
                    rec["loss_q05"]=((u<0)&(r[m+"_q"]<.05)).sum()
                if stage=="adult":
                    rec["rho"]=spearmanr(r.Fold,u).statistic
                    rec["same_sign"]=(r.Fold*u>0).sum()
                out.append(rec)
            if m=="classified_sum":
                continue
            for label in ["K119ub_Up","K119ub_Down"]:
                for sign in [1,-1]:
                    for sig in [True,False]:
                        yes=(df[m+"_delta"]*sign>0)&((df[m+"_q"]<.05) if sig else True)
                        a=yes[df.Annotation==label];b=yes[df.Annotation=="K119ub_Invariant"]
                        cells=np.array([[a.sum(),len(a)-a.sum()],[b.sum(),len(b)-b.sum()]])
                        od=odds_ratio(cells)
                        ci=od.confidence_interval()
                        ors.append(dict(stage=stage,mode=mode,mark=m,group=label,sign=sign,sig=sig,target_yes=a.sum(),
                            target_n=len(a),bg_yes=b.sum(),bg_n=len(b),odds=od.statistic,low=ci.low,high=ci.high))
    return out,ors

def main():
    ORIG.mkdir(exist_ok=True)
    OUTDIR.mkdir(exist_ok=True)
    historical()
    gene=[];peaks=[];odds=[]
    for stage in ["adult","P12"]:
        for kind in ["peaks","genes"]:
            a=load(stage,kind)
            write(a,OUTDIR/f"{stage}_{kind}.tsv.gz",float_format="%.12g")
            if kind=="genes":
                gene.extend(gene_compare(a,stage))
            else:
                p,o=peak_compare(a,stage)
                peaks.extend(p);odds.extend(o)
    gene=pd.DataFrame(gene); peaks=pd.DataFrame(peaks); odds=pd.DataFrame(odds)
    write(gene,OUTDIR/"legacy_genes.tsv");write(peaks,OUTDIR/"legacy_peaks.tsv");write(odds,OUTDIR/"legacy_odds.tsv")
    print(gene.to_string(index=False))
    print(peaks.query("stage=='adult' and mode=='legacy_intervals'").to_string(index=False))
    print(odds.query("stage=='adult' and mode=='legacy_intervals' and mark=='mc'").to_string(index=False))
    z=read(ORIG/"102_k119ub_enrichment_fisher.tsv")
    for i,row in z.iterrows():
        rec=odds[(odds.stage=="adult")&(odds["mode"]=="legacy_intervals")&(odds.mark==row.modification.lower()[1:])&
                 (odds.group=={"K119ub Gained":"K119ub_Up","K119ub Lost":"K119ub_Down"}[row.target_category])&
                 (odds.sign==(1 if row.direction=="Hypermethylated" else -1))&odds.sig].iloc[0]
        assert (rec.target_yes,rec.target_n,rec.bg_yes,rec.bg_n)==(row.target_sig,row.target_total,row.bg_sig,row.bg_total)
        assert abs(rec.odds-row.OR)<.001
    write(pd.DataFrame(sources.items(),columns=["file","sha256"]),OUTDIR/"sources.tsv")

if __name__=="__main__":
    main()
