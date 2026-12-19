# reviews/strand_biology/hairpin.py
"""Independent re-read of public DNMT controls to identify strand orientation and paired effects."""
import argparse
import csv
import hashlib
import platform
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
from tet_panel import reverse

# Constant outside sequences as displayed after conversion in the two archived readmes.
# They identify the central CpG of each half in the deposited text files.
LEFT = "GAGTGTGATTAGGTTTTTATTGTT"
RIGHT = "GGTAGTGAGAGTTTAGTTATATTT"
PAIRS = {"AT":"A","CG":"C","TG":"C","GC":"G","GT":"G","TA":"T"}
TARGET = {"dukatz_r1":(19273,39109), "dukatz_r2":(20569,39395), "dukatz_control":(68,35037)}


def decode(path, n):
    """Retain matching outer boundaries, reconstructed flanks and two readable CpG calls."""
    rows=[]
    stat=Counter()
    for seq in path.read_text().splitlines():
        stat["raw"]+=1
        if not seq.startswith(LEFT) or not seq.endswith(RIGHT):
            stat["wrong_boundaries"]+=1
            continue
        c1=len(LEFT)+10
        c2=len(seq)-len(RIGHT)-12
        left=seq[c1-n:c1+2+n]
        right=seq[c2-n:c2+2+n]
        if left[n:n+2] not in ("CG","TG") or right[n:n+2] not in ("CG","TG"):
            stat["bad_cg"]+=1
            continue
        word="".join(PAIRS.get(a+b,"?") for a,b in zip(left,right[::-1],strict=True))
        if "?" in word:
            stat["ambiguous"]+=1
            continue
        # Independently reconstruct the original left sequence using the G positions
        # opposite C or T. Both original strands must agree after reconstruction.
        repaired="".join("C" if b=="G" else a for a,b in zip(left,right[::-1],strict=True))
        opp="".join("C" if b=="G" else a for a,b in zip(right,left[::-1],strict=True))
        assert word==repaired and reverse(word)==opp
        stat["kept"]+=1
        rows.append((word[n-3:n+5], int(left[n]=="C"),int(right[n]=="C")))
    assert sum(v for k,v in stat.items() if k!="raw")==stat["raw"]
    return pd.DataFrame(rows,columns=["plus_word","left","right"]),dict(stat)


def validate_d1(d, profile, label, depth):
    for case,frame in (("all",d),("partner_C",d[d.left==1])):
        by=frame.assign(hexamer=frame.plus_word.str.slice(1,7).map(reverse)).groupby("hexamer").right.agg(["sum","count"])
        assert len(by)==256
        p=by["sum"]/by["count"]
        fwd,rev=profile.loc[p.index,"HM"].values,profile.loc[p.index.map(reverse),"HM"].values
        yield dict(file=label,matched=depth,case=case,n=len(frame),frac_protected=frame.right.mean(),
                   min_count=by["count"].min(),mean_count=by["count"].mean(),
                   r_target=np.corrcoef(p,fwd)[0,1],r_opposite=np.corrcoef(p,rev)[0,1],
                   r_log_target=np.corrcoef(p,np.log(fwd))[0,1],r_log_opposite=np.corrcoef(p,np.log(rev))[0,1])


def assay_3a(d,scores,label,n,stat):
    frame=d.join(scores,on="plus_word",how="left",validate="m:1")
    assert frame.plus_A.notna().all()
    y=100*(frame.left-frame.right)
    terms=["A","B","TM","D1"]
    x=frame[["difference_"+x for x in terms]].to_numpy()
    design=np.column_stack([np.ones(len(x)),x])
    coefs,_,rank,_=np.linalg.lstsq(design,y,rcond=None)
    assert rank==5
    # Symmetry under exchange of read labels should hold for the oriented estimates.
    assert (frame.minus_word==frame.plus_word.map(reverse)).all()
    assert np.allclose(x[:,0],frame.plus_A-frame.minus_A)
    print(label,n,"coverage",stat,"control/trial left and right",int(frame.left.sum()),int(frame.right.sum()),
          "published counts",TARGET[label])
    rows=[]
    for key,selected in {
        "all":np.ones(len(frame),bool), "strong_A":abs(x[:,0])>=2,
        "aligned":(abs(x[:,0])>=1) & (np.sign(x[:,0])*x[:,2]>=.5),
        "opposed":(abs(x[:,0])>=1) & (np.sign(x[:,0])*x[:,2]<=-.5),
    }.items():
        a=selected & (x[:,0]!=0)
        winner=np.where(x[a,0]>0, frame.left[a],frame.right[a])
        other=np.where(x[a,0]>0,frame.right[a],frame.left[a])
        better=int((winner>other).sum())
        worse=int((winner<other).sum())
        both=int(((winner==1)&(other==1)).sum())
        neither=int(((winner==0)&(other==0)).sum())
        assert len(winner)==better+worse+both+neither
        gap=100*(better-worse)/len(winner)
        assert np.isclose(gap,100*np.mean(winner-other))
        assert np.isclose(gap,np.mean(np.sign(x[a,0])*y[a]))
        rows.append(dict(file=label,n_match=n,group=key,n=len(winner),first_only=better,other_only=worse,
                         both=both,neither=neither,gap_pp=gap,
                         fraction_first_if_discordant=better/(better+worse) if better+worse else np.nan))
    fit=dict(file=label,n_match=n,n=len(frame),**dict(zip(["intercept"]+terms,coefs,strict=True)))
    fit["A_only"]=np.polyfit(x[:,0],y,1)[0]
    # Margin for the same word, on either the left or the right half.
    by=[]
    for obs,context in [("left","plus_word"),("right","minus_word")]:
        for bases in (6,8):
            word=frame[context].str.slice(1,7) if bases==6 else frame[context]
            g=frame.groupby(word)[obs].agg(["sum","count"]).reset_index()
            g.columns=["context","protected","calls"]
            by.append(g.assign(file=label,n_match=n,side=obs,bases=bases))
    return rows,fit,by


def run(args):
    args.out.mkdir(exist_ok=False,parents=True)
    profile=pd.read_csv(args.d1,sep="\t",index_col="hexamer")
    scores=pd.read_csv(args.scores,sep="\t",index_col="plus_word")
    assert len(scores)==4096
    d1,quality,groups,fits,contexts=[],[],[],[],[]
    for r in csv.DictReader(args.manifest.open(),delimiter="\t"):
        path=args.store/r["local"]
        assert hashlib.sha256(path.read_bytes()).hexdigest()==r["sha256"]
        if path.suffix!=".tsv":continue
        label=path.stem
        for n in (10,3):
            d,stat=decode(path,n)
            quality.append(dict(file=label,n_match=n,**stat,left_C=int(d.left.sum()),right_C=int(d.right.sum())))
            if label=="adam_hm":
                d1.extend(validate_d1(d,profile,label,n))
            else:
                row,fit,by=assay_3a(d,scores,label,n,stat)
                groups.extend(row)
                fits.append(fit)
                contexts.extend(by)
    for name,data in [("DNMT1",d1),("quality",quality),("DNMT3A",groups),("fits",fits)]:
        table=pd.DataFrame(data)
        print(table.round(5).to_string(index=False))
        table.to_csv(args.out/(name+".tsv"),sep="\t",index=False,float_format="%.12g",na_rep="NA")
    counts=pd.concat(contexts)
    counts.to_csv(args.out/"contexts.tsv",index=False,sep="\t")
    rows=[]
    for (label,n,side,size),d in counts.groupby(["file","n_match","side","bases"]):
        p=d.set_index("context").eval("protected/calls")
        forward=scores.plus_A.copy()
        if size==6:
            forward=forward.groupby(forward.index.str.slice(1,7)).mean()
        rows.append(dict(file=label,n_match=n,side=side,bases=size,words=len(p),min_depth=d.calls.min(),
                         r_target=np.corrcoef(p,forward.loc[p.index])[0,1],
                         r_opposite=np.corrcoef(p,forward.loc[p.index.map(reverse)])[0,1]))
    checks=pd.DataFrame(rows)
    checks.to_csv(args.out/"transfer.tsv",index=False,sep="\t",float_format="%.12g")
    print(checks.round(5).to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("store","manifest","scores","d1","out"):
        p.add_argument(key,type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
