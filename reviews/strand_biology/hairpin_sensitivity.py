# reviews/strand_biology/hairpin_sensitivity.py
"""Evaluate strand ascertainment and flanking biases independently on each hairpin reaction."""
import argparse
import csv
import hashlib
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from hairpin import LEFT, RIGHT, PAIRS, TARGET
from tet_panel import reverse


def parse(path):
    # Read the two halves in their own orientation. This independently extracts
    # bases from one half with corresponding bases committed by its opposite half.
    observed = path.read_text().splitlines()
    assert len(set(observed))==len(observed)
    records=[]
    for read in observed:
        if not (read.startswith(LEFT) and read.endswith(RIGHT)):
            continue
        a=read[len(LEFT):len(LEFT)+22]
        b=read[-len(RIGHT)-22:-len(RIGHT)]
        if a[10:12] not in ("CG","TG") or b[10:12] not in ("CG","TG"):
            continue
        left="".join("C" if q=="G" else p for p,q in zip(a,b[::-1],strict=True))
        right="".join("C" if q=="G" else p for p,q in zip(b,a[::-1],strict=True))
        bad=[min(abs(i-10),abs(i-11)) for i,(p,q) in enumerate(zip(a,b[::-1],strict=True)) if p+q not in PAIRS]
        max_n=min(bad,default=11)-1
        if max_n==10:
            assert reverse(left)==right
        records.append((left,int(a[10]=="C"),int(b[10]=="C"),max_n))
    print(path.name,"nominal left C",sum(s[len(LEFT)+10:len(LEFT)+12]=="CG" for s in observed),
          "nominal right C",sum(s[-len(RIGHT)-12:-len(RIGHT)-10]=="CG" for s in observed))
    return pd.DataFrame(records,columns=["original","left","right","n_max"])


def quality_scan(d, label):
    for status in range(11):
        a=d.loc[d.n_max>=status]
        yield dict(file=label,flank=status,reads=len(a),left_C=a.left.sum(),right_C=a.right.sum(),
                   published_C=TARGET[label][0],published_reads=TARGET[label][1])


def fit(g, scope, name, l, r, x, rows, w):
    outcome = 100*(l-r)
    model = np.column_stack([np.ones(len(x)),x])
    coefs,_,rank,_ = np.linalg.lstsq(model*np.sqrt(w[:,None]),outcome*np.sqrt(w),rcond=None)
    assert rank==model.shape[1]
    keys=["intercept","A","B","TM","D1","far_A","far_TM"]
    row=dict(file=name,scope=scope,rows=rows,n_design_rows=len(x),
             raw_gap_pp=np.average(outcome,weights=w),mean_dA=np.average(x[:,0],weights=w),
             **dict(zip(keys,coefs,strict=False)))
    sign=np.sign(x[:,0])
    for test,mask in (("strong_A",abs(x[:,0])>=2),
                      ("aligned",(abs(x[:,0])>=1)&(sign*x[:,2]>=.5)),
                      ("opposed",(abs(x[:,0])>=1)&(sign*x[:,2]<=-.5))):
        row[test+"_gap_pp"]=np.average((outcome*sign)[mask],weights=w[mask])
    g.append(row)


def by_context(d, scores, label, output, profiles, primary):
    word=d.original.str.slice(7,15)
    far=d.original.str.slice(1,4)+"CG"+d.original.str.slice(-4,-1)
    cols=["difference_"+k for k in ("A","B","TM","D1")]
    x=scores.loc[word,cols].to_numpy()
    left,right=d.left.values.astype(float),d.right.values.astype(float)
    fit(output,"all",label,left,right,x,len(d),np.ones(len(d)))
    for key in ["A","B","TM","D1","intercept"]:
        assert abs(output[-1][key]-primary.loc[label,key])<1e-7
    xf=scores.loc[far,["difference_A","difference_TM"]].to_numpy()
    fit(output,"plus_outer",label,left,right,np.column_stack([x,xf]),len(d),np.ones(len(d)))
    ok=~d.original.duplicated(keep=False)
    fit(output,"no_repeated_22mer",label,left[ok],right[ok],x[ok],ok.sum(),np.ones(ok.sum()))
    for k in [6,8]:
        words=word if k==8 else word.str.slice(1,7)
        agg=d.groupby(words)[["left","right"]].agg(["sum","count"])
        values=pd.DataFrame({"n":agg.left["count"],"left":agg.left["sum"],
                             "right":agg.right["sum"]}).sort_index()
        values.index.name="word"
        assert (values.n==agg.right["count"]).all()
        values["rc"]=values.index.map(reverse)
        values["bases"]=k
        values["file"]=label
        values["n_rc"]=values.reindex(values.rc).n.values
        values["right_rc"]=values.reindex(values.rc).right.values
        values["probability"]=.5*(values.left/values.n + values.right_rc/values.n_rc)
        profiles.append(values.reset_index())
        if k!=8:
            continue
        shared=values.dropna()
        assert set(shared.rc)==set(shared.index)
        x2=scores.loc[shared.index,cols].to_numpy()
        obs=shared.left.values/shared.n.values
        other=shared.right.values/shared.n.values
        weight=np.ones(len(shared))
        fit(output,"balanced",label,obs,other,x2,shared.n.sum(),weight)
        fit(output,"balanced_left",label,2*obs,np.zeros_like(obs),x2,shared.n.sum(),weight)
        fit(output,"balanced_right",label,np.zeros_like(obs),2*other,x2,shared.n.sum(),weight)
        # The half-specific coefficient is an orientation contrast made with a single
        # read half and an equal weight for every observed word and its reverse.
        for pair in output[-2:]:
            pair["intercept"]=np.nan
            pair["raw_gap_pp"]=np.nan
        for metric in ("A","B","TM","D1","strong_A_gap_pp","aligned_gap_pp","opposed_gap_pp"):
            assert np.isclose(output[-3][metric],.5*(output[-2][metric]+output[-1][metric]))
        print(label,"unmatched words",len(values)-len(shared),"unobserved",4096-len(values))


def run(args):
    args.out.mkdir(exist_ok=False,parents=True)
    scores=pd.read_csv(args.scores,sep="\t").set_index("plus_word")
    primary=pd.read_csv(args.fits,sep="\t").query("n_match==10").set_index("file")
    validated=pd.read_csv(args.qc,sep="\t").query("n_match==10").set_index("file")
    qc,checks,profiles=[],[],[]
    for rec in csv.DictReader(args.manifest.open(),delimiter="\t"):
        path=args.store/rec["local"]
        if path.stem not in TARGET:
            continue
        assert hashlib.sha256(path.read_bytes()).hexdigest()==rec["sha256"]
        d=parse(path)
        label=path.stem
        qc.extend(quality_scan(d,label))
        high=d.query("n_max==10")
        assert len(high)==validated.loc[label,"kept"]
        seq="".join(high.original)
        print(label,"retained",len(high),"unique 22-mers",high.original.nunique(),
              "L nucleotides outside CG",dict((b,seq.count(b)-len(high)*(b in 'CG')) for b in "ACGT"))
        by_context(high,scores,label,checks,profiles,primary)
    table=pd.DataFrame(checks)
    table.to_csv(args.out/"fits.tsv",sep="\t",index=False,na_rep="NA",float_format="%.12g")
    print(table.round(4).to_string(index=False))
    pd.DataFrame(qc).to_csv(args.out/"flank_qc.tsv",sep="\t",index=False)
    records=pd.concat(profiles)
    records.to_csv(args.out/"profiles.tsv",sep="\t",index=False,na_rep="NA",float_format="%.12g")
    six=records.query("bases==6").pivot(index="word",columns="file",values="probability")
    assert six.shape==(256,3) and not six.isna().any().any()
    print("6-mer probabilities, both read halves")
    print(six.corr().to_string())
    print("6-mer gap correlation")
    print((six-six.loc[six.index.map(reverse)].values).corr().to_string())
    six["mean"]=six[["dukatz_r1","dukatz_r2"]].mean(axis=1)
    six["rc"]=six.index.map(reverse)
    six["z"]=(six["mean"]-six["mean"].mean())/six["mean"].std(ddof=0)
    six["difference_z"]=six.z-six.loc[six.rc,"z"].values
    six.to_csv(args.out/"dnmt3a.tsv",sep="\t",float_format="%.12g")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("store","manifest","scores","fits","qc","out"):
        parser.add_argument(key,type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__)
    run(parser.parse_args())
    print(datetime.now(timezone.utc),"complete")
