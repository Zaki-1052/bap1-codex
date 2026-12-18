# investigations/assay_qc/deep_control.py
"""Test the evoC pUC19 interval against separately supplied EM-seq methylKit calls."""
import re
from itertools import combinations
from clip_identity import LEFT,RIGHT,HERE
from puc19 import SEQ
from common import *
from scipy.stats import t

MARGINS=[0,1,5,10,15,20,25,30,50,75,100,150,200,300,400]

def load_data():
    qc=read(R/"investigations/noncg/results/deep_meta.tsv")
    raw=[];inputs=[]
    for meta in qc.itertuples():
        f=one(P/"new/puc19_cpg",meta.library.split("index_")[-1]+"_pUC19_CpG.tsv")
        df=read(f)
        assert len(df)==346 and df.base.is_unique and set(df.chr)=={"plasmid_puc19c"}
        assert set(df.strand)=={"R","F"} and (df.coverage>0).all()
        assert ((df.freqC+df.freqT-100).abs()<.011).all()
        df["pos0"]=df.base-1
        df["dyad"]=df.pos0-(df.strand=="R").astype(int)
        assert all(SEQ[i:i+2]=="CG" for i in df.dyad)
        assert (df.groupby("dyad").size()==2).all()
        # freqC is rounded to 0.01 percent. At these depths only one integer is admissible.
        assert df.coverage.max()<10000
        df["m"]=(df.coverage*df.freqC/100).round().astype(int)
        df["u"]=df.coverage-df.m
        assert ((100*df.m/df.coverage-df.freqC).abs()<=.00500001).all()
        assert abs(df.m.sum()/df.coverage.sum()-meta.puc19_cpg_rate)<.000051
        df["relative_coverage"]=df.coverage/df.coverage.median()
        raw.append(df.assign(sample=meta.sample_id,genotype=meta.genotype,sex=meta.sex))
        inputs.append(dict(sample=meta.sample_id,path=str(f),sha256=hash_file(f),reported=meta.puc19_cpg_rate,
                           observed=df.m.sum()/df.coverage.sum()))
    assert len(raw)==8
    write(pd.DataFrame(inputs),HERE/"em_inputs.tsv")
    x=pd.concat(raw,ignore_index=True)
    write(x,HERE/"em_control_calls.tsv.gz")
    return x

def summarize(d):
    by=[]
    for label,keep in [("full",np.ones(len(d),bool)),("remove_dyads",~d.dyad.between(LEFT-1,RIGHT-1)),
                       ("remove_inside_dyads",~d.dyad.between(LEFT,RIGHT-2)),
                       *[(f"pad_{m}",~d.pos0.between(LEFT-m,RIGHT+m-1)) for m in MARGINS]]:
        df=d[keep].copy()
        x=df.groupby(["sample","genotype","sex"]).agg(m=("m","sum"),u=("u","sum"),coverage=("coverage","sum"),
                            n_sites=("pos0","size"),median_cov=("coverage","median"),mean_site_pct=("freqC","mean")).reset_index()
        x["rate_pct"]=100*x.m/x.coverage
        by.append(x.assign(mask=label))
    samples=pd.concat(by,ignore_index=True)
    write(samples,HERE/"em_mask_samples.tsv")
    sums=[]
    for m,g in samples.groupby("mask",sort=False):
        c=g.loc[g.genotype=="ctrl","rate_pct"].values
        k=g.loc[g.genotype=="mut","rate_pct"].values
        delta=k.mean()-c.mean()
        va=c.var(ddof=1)/4;vb=k.var(ddof=1)/4
        se=np.sqrt(va+vb)
        df=(va+vb)**2/((va**2+vb**2)/3)
        half=t.ppf(.975,df)*se
        sums.append(dict(mask=m,n_sites_per_sample=g.n_sites.iloc[0],ctrl_mean=c.mean(),mut_mean=k.mean(),delta_pp=delta,
                         lo=delta-half,hi=delta+half,mut_minus_ctrl_equal_site=g.loc[g.genotype=="mut","mean_site_pct"].mean()-
                         g.loc[g.genotype=="ctrl","mean_site_pct"].mean()))
    summary=pd.DataFrame(sums)
    write(summary,HERE/"em_mask_summary.tsv")
    print(summary.to_string(index=False))
    return samples

def excess(d):
    # A falsifiable check for local excess of sequenced material associated with the second signal.
    # Assuming a control coverage shape, subtract expected spike counts scaled by unaffected sites.
    panel=[]
    for method,hot in [("contained_dyads",d.dyad.between(LEFT,RIGHT-2)),("edge_touching",d.dyad.between(LEFT-1,RIGHT-1)),
                       ("padded",d.pos0.between(LEFT-20,RIGHT+19))]:
        base=d[~d.pos0.between(LEFT-20,RIGHT+19)].groupby("sample").coverage.sum()
        h=d[hot].groupby("sample")[["coverage","m","u"]].sum()
        ctrl=h.index[h.index.str.startswith("ctrl")]
        for j in h.index:
            use=ctrl[ctrl!=j]
            ref=h.loc[use].sum()/base[use].sum()*base[j]
            z=h.loc[j]-ref
            panel.append(dict(sample=j,genotype=j.split("_")[0],region=method,n_sites=hot.sum()/8,
                     cov=h.loc[j,"coverage"],m=h.loc[j,"m"],u=h.loc[j,"u"],other_cov=base[j],
                     observed_expected=h.loc[j,"coverage"]/ref.coverage,coverage_excess=z.coverage,
                     m_excess=z.m,excess_pct=(100*z.m/z.coverage if j.startswith("mut") else np.nan)))
    y=pd.DataFrame(panel)
    write(y,HERE/"em_coverage_excess.tsv")
    print(y.query("region=='contained_dyads'").to_string(index=False))

if __name__=="__main__":
    x=load_data()
    summarize(x)
    excess(x)
