# reviews/strand_biology/tet_source_check.py
"""Document which cross-assay checks can be reproduced from the Ravichandran workbooks."""
import argparse
import math
from pathlib import Path
from datetime import datetime, timezone
import platform
import numpy as np
import openpyxl
import pandas as pd
from tet_panel import slopes


def run(args):
    ref=pd.DataFrame.from_dict(slopes(args.source/"slopes.txt"),orient="index")
    ref=ref[["non_CGI_84","non_CGI_72","non_CGI_Dec","ALL_84"]]
    book=openpyxl.load_workbook(args.source/"tet3.xlsx",read_only=True,data_only=True)
    rows=list(book["all"].values)
    assert rows[30][2]=="Analyzed C" and rows[87][3]=="average slope"
    series=[]
    for col in range(4,259):
        seq="".join(str(rows[j-1][col]) for j in range(34,26,-1))
        if len(seq)!=8:
            assert col in (257,258) and rows[29][col]!="G"
            print("Incomplete flank of non-CG substrate, column", col+1)
            continue
        assert seq[3]=="C"
        if seq[4]!="G": continue
        rate=rows[87][col]
        assert math.isclose(rate,(rows[82][col]+rows[85][col])/2) and rate>0
        series.append((seq[1:7],rate,math.log2(rate)))
    obs=pd.DataFrame(series,columns=["hexamer","activity","log2activity"]).set_index("hexamer")
    print("mTET3 assay table entries",len(obs),"distinct CG hexamers",obs.index.nunique())
    print("Highest/lowest single-substrate activities",obs.activity.idxmax(),obs.activity.max(),obs.activity.idxmin(),obs.activity.min())
    print("Figs 4C/E. Arithmetic mean velocity then log, or average log after per-site averaging")
    for label,data in [("all_sites",obs),("hexamer_mean",obs.groupby(level=0).mean()),
                       ("hexamer_median",obs.groupby(level=0).median())]:
        y=data.join(ref)
        for col in ["non_CGI_84","non_CGI_72","non_CGI_Dec"]:
            print(label,col,"r^2",y[col].corr(np.log2(y.activity))**2,y[col].corr(y.log2activity)**2)
    print("Fig 6G. TET3 vs decitabine",ref.non_CGI_84.corr(ref.non_CGI_Dec),
          "r^2",ref.non_CGI_84.corr(ref.non_CGI_Dec)**2)
    print("Fig 4G. WGBS vs ACE r^2")
    for mask in ("all","expanded_nonCGI"):
        y=pd.read_csv(args.rates/(mask+".tsv"),sep="\t")
        print(mask,y.WGBS_pp_per_h.corr(y.ACE_pp_per_h)**2)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("source","rates"):
        p.add_argument(key,type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__,openpyxl.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
