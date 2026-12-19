# reviews/strand_biology/feasibility.py
"""Show what the published-in-project evoC marginal summaries alone could imply under ideal detection."""
import argparse
import hashlib
import platform
from datetime import datetime, timezone
from pathlib import Path
import itertools

import numpy as np
import pandas as pd

ARMS=["gain","gain_KR","gain_Aclow"]
STATES=["adult_ctrl","adult_mut","P12_ctrl","P12_mut"]
READOUTS=["T","M","H","untyped"]


def witness(a,b,together):
    # Couple binary modification at the two margins and independently distribute each
    # modified marginal's M/H/untyped composition within any modified cell of the joint.
    joints=np.empty((4,4))
    t0,t1=a[1:].sum(),b[1:].sum()
    joints[0,0]=100-t0-t1+together
    joints[1:,0]=a[1:]*(t0-together)/t0
    joints[0,1:]=b[1:]*(t1-together)/t1
    joints[1:,1:]=np.outer(a[1:]/t0,b[1:]/t1)*together
    assert joints.min()>-1e-8
    np.testing.assert_allclose(joints.sum(1),a,atol=1e-8)
    np.testing.assert_allclose(joints.sum(0),b,atol=1e-8)
    return joints


def run(args):
    data=[]
    for file in ["rates.tsv.gz","rates_by_screen.tsv.gz"]:
        path=args.input/file
        print(file,hashlib.sha256(path.read_bytes()).hexdigest())
        data.append(pd.read_csv(path,sep="\t"))
    reported,split=data
    results=[]
    examples=[]
    for rule,group,state in itertools.product(["all1","all3"],ARMS,STATES):
        q=split.query("rule==@rule and method=='strong' and group==@group and effect==@state and chemical in @READOUTS")
        assert len(q)==32
        rates=q.groupby("chemical")[["favored","other"]].mean().loc[READOUTS]
        z=reported.query("rule==@rule and method=='strong' and group==@group and effect==@state and chemical in @READOUTS")
        ref=z.pivot(index="chemical",columns="side",values="value")
        np.testing.assert_allclose(ref.loc[rates.index,rates.columns],rates,atol=1.e-7)
        np.testing.assert_allclose(rates.iloc[0],rates.iloc[1:].sum(0),atol=1.e-7)
        tf,to=rates.loc["T"]
        # These are mathematical bounds conditional on fixed aggregate marginals, not
        # statistical lower confidence limits for the DNA samples.
        dt,dm,dh,du=(rates.favored-rates.other).values
        uf,uo=rates.loc["untyped"]
        low=abs(dt)
        high=min(tf+to,200-tf-to)
        min_either=max(low,dm-uo,-dm-uf,dh-uo,-dh-uf)
        tag=dict(group=group,rule=rule,state=state)
        results.append(dict(**tag,n_min=q.sites.min(),n_max=q.sites.max(),gap_T=dt,gap_M=dm,gap_H=dh,gap_untyped=du,
                            min_binary=low,max_binary=high,any_difference_at_least=min_either))
        for label,together,verify in [("low",min(tf,to),low),("high",max(0,tf+to-100),high)]:
            joint=witness(np.r_[100-tf,rates.favored.values[1:]],np.r_[100-to,rates.other.values[1:]],together)
            np.testing.assert_allclose(joint[1:,0].sum()+joint[0,1:].sum(),verify,atol=1e-7)
            names=["C","M","H","untyped"]
            for i,j in itertools.product(range(4),repeat=2):
                examples.append(dict(**tag,binary_discordance=label,favored=names[i],other=names[j],
                                     possible_percent=joint[i,j]))
    tab=pd.DataFrame(results)
    tab.to_csv(args.out/"feasibility.tsv",mode="x",sep="\t",index=False,float_format="%.10g")
    pd.DataFrame(examples).to_csv(args.out/"hypothetical.tsv",mode="x",sep="\t",index=False,float_format="%.10g")
    print(tab.round(4).to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("input","out"):p.add_argument(key,type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
