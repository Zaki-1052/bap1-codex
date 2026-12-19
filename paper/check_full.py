# paper/check_full.py
"""Independently recount the full-width comparison from exported BED4 files with BEDTools."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
from io import StringIO
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE / "fullpeaks"
BED = ["chrom","start","end"]
BT = Path(os.environ["MARINER"])/"bin/bedtools"
MARK = {"H3K27ac":"K27ac", "H3K27me3":"K27me3", "H2AK119ub":"K119ub", "ATAC":"ATAC"}
MASK = HERE / "sources/mm10_permutation_mask.bed"


def intersect(a,b):
    # Convert BEDTools output to hit indicators. All source BED rows remain in their original order.
    call = [BT, "intersect", "-a", a, "-b", b, "-c"]
    z = subprocess.run(call,check=True,capture_output=True,text=True)
    return pd.read_table(StringIO(z.stdout),header=None)


def run(work):
    print(subprocess.check_output([BT,"--version"],text=True))
    inp = pd.read_parquet(BASE/"inputs.parquet")
    early = pd.read_parquet(BASE/"early_bins.parquet")
    target = pd.read_parquet(HERE/"evidence/paper_targets.parquet")
    values = pd.read_table(BASE/"effects.tsv").set_index(["stage","rule","query","target"],verify_integrity=True)
    mem = pd.read_parquet(BASE/"membership.parquet").set_index(["stage","assay",*BED],verify_integrity=True).sort_index()
    count=0
    def make_bed(name,x):
        p=work/(name+".bed")
        x[BED].to_csv(p,header=False,sep="\t",index=False)
        return p
    def keep(x):
        return intersect(make_bed("raw",x),MASK).iloc[:,-1].eq(0).to_numpy()
    early=early.loc[keep(early)].copy()
    series={"early":{k:early[early[k]] for k in early if k.endswith("_P13")},
            "paper":{k:t for k,t in target.groupby("target") if k!="mask"}}
    alt=pd.read_table(HERE.parent/"reviews/audit_contacts/loops/adult_refits.tsv.gz")
    alt=alt[alt.rule=="finest"]
    arms=pd.concat([alt[["chr"+a,"start"+a,"end"+a,"FDR","logFC"]].set_axis(BED+["q","fc"],axis=1) for a in "12"])
    arms=arms.loc[keep(arms)]
    series["finest"]={"loops_up":arms[(arms.q<.05)&(arms.fc>0)],"loops_down":arms[(arms.q<.05)&(arms.fc<0)],
                      "loops_invariant":arms[arms.q>=.05]}
    entries=0
    for path in sorted(BASE.glob("*.bed.gz")):
        age,long_name = path.name.removesuffix(".bed.gz").split("_")
        mark=MARK[long_name]
        x=pd.read_table(path,header=None,names=BED+["label"])
        assert not x.duplicated(BED).any()
        x.label=x.label.map({"up":1,"down":-1,"below_cutoff":0})
        ref=inp[(inp.assay==mark)&(inp.stage==age)]
        np.testing.assert_array_equal(ref[BED+["label"]],x)
        x=x.loc[keep(x)].reset_index(drop=True)
        source=make_bed("queries",x)
        frame=mem.loc[(age,mark)].reindex(pd.MultiIndex.from_frame(x[BED]))
        np.testing.assert_array_equal(frame.label,x.label)
        entries+=len(x)
        for rule in (["early"] if age=="P12" else ["paper","finest"]):
            for name,d in series[rule].items():
                z=intersect(source, make_bed("target",d))
                np.testing.assert_array_equal(z.iloc[:,0:3],x[BED])
                h=z.iloc[:,3].to_numpy()>0
                np.testing.assert_array_equal(h,frame[rule+"_"+name].to_numpy())
                for sign,label in [(1,"up"),(-1,"down")]:
                    ids=x.label.to_numpy()==sign
                    observed=[h[ids].sum(),ids.sum(),h[~ids].sum(),(~ids).sum()]
                    row=values.loc[(age,rule,mark+"_"+label,name)]
                    np.testing.assert_array_equal(observed,row[["hits","n","other_hits","others"]])
                    count+=1
        print(path.name,len(x),"eligible intervals")
    assert entries==len(mem) and count==len(values)==120
    print("PASS",len(inp),"assay-specific BED records,",entries,"eligible rows and",count,"four-count comparisons")


if __name__ == "__main__":
    with TemporaryDirectory(dir=Path(os.environ["WORK"])/"scratch") as folder:
        run(Path(folder))
