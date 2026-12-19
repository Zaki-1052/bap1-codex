# reviews/strand_biology/maintenance.py
"""Verify and export the continuous sequence controls in Adam et al. NAR 2023 Data Set 1."""
import argparse
import hashlib
import io
import itertools
import platform
import subprocess
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from tet_panel import reverse


def run(args):
    url = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10359454.1/gkad465_supplemental_files.zip"
    if not args.archive.exists():
        proc = subprocess.run(["curl", "-fsSL", "--max-time", "45", "--max-filesize", "1500000", url],
                              stdout=subprocess.PIPE, check=True)
        args.archive.write_bytes(proc.stdout)
    sha = hashlib.sha256(args.archive.read_bytes()).hexdigest()
    assert sha=="7546912a1086918eb28546770c98c3f9f71b79a865e81c36e29ce298129d17b2"
    print(url,sha,args.archive.stat().st_size)
    with zipfile.ZipFile(args.archive) as z:
        raw = z.read("Data_Set_1.xlsx")
        print("Data_Set_1.xlsx",hashlib.sha256(raw).hexdigest())
    workbook = openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    assert workbook.sheetnames == ["Tabelle1"]
    rows=list(workbook["Tabelle1"].values)
    assert rows[0][0]=="NNCGNN sequence" and rows[0][1]=="Rel. methylation rate" and rows[0][4]=="SEM (%)"
    assert rows[1][1:]==("HM","OH","UM","HM","OH","UM")
    data = pd.DataFrame(rows[2:],columns=["hexamer","HM","OH","UM","HM_sem_pct","OH_sem_pct","UM_sem_pct"])
    data.hexamer=data.hexamer.str.replace(" ","")
    expected = {a+b+"CG"+c+d for a,b,c,d in itertools.product("ACGT",repeat=4)}
    assert len(data)==256 and set(data.hexamer)==expected
    data=data.set_index("hexamer").sort_index()
    assert np.isfinite(data.values).all() and (data>0).all().all()
    q=data.HM/data.UM
    assert q.idxmax()=="GGCGAC" and q.idxmin()=="ACCGGA"
    for label,ratio in [("HM/UM",q),("HM/OH",data.HM/data.OH)]:
        print(label,"mean",ratio.mean(),"min",ratio.idxmin(),ratio.min(),"max",ratio.idxmax(),ratio.max())
    fields=["HM","OH","UM"]
    ranks=data[fields].rank(ascending=False)
    # Fig S8 prints the sequence of the already modified strand from Table S1.
    assert list(ranks.loc["TACGGA"])==[37,52,3] and list(ranks.loc["CTCGCG"])==[182,169,214]
    print("Ranks including reverse complements of the two labels in Fig S8")
    print(ranks.loc[["TACGGA","TCCGTA","CTCGCG","CGCGAG"]].to_string())
    print("Rates",data[fields].corr().to_string())
    data["rc"] = data.index.map(reverse)
    for x in fields:
        log=np.log(data[x].to_numpy())
        data["log_z_"+x] = (log-log.mean())/log.std()
        data["d_log_z_"+x] = data["log_z_"+x]-data.loc[data.rc,"log_z_"+x].values
    print("Compare 2023 HM with 2020 five-level ordinal score in reference table.")
    print(args.scores.name,hashlib.sha256(args.scores.read_bytes()).hexdigest())
    ref=pd.read_csv(args.scores,sep="\t")
    assert len(ref)==4096 and all(ref.plus_word.map(reverse)==ref.minus_word)
    aligned=data.loc[ref.plus_word.str.slice(1,7)].reset_index()
    x=pd.concat([aligned,ref],axis=1)
    print(x[fields+["plus_D1","minus_D1"]].corr().to_string())
    measures=["d_log_z_"+f for f in fields]+["difference_"+f for f in ("D1","A","B","TM","TH","E1","E2")]
    print(x[measures].corr().round(4).to_string())
    data.to_csv(args.out,sep="\t",mode="x",float_format="%.14g")
    print(args.out.name,hashlib.sha256(args.out.read_bytes()).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("archive","scores","out"):
        p.add_argument(name,type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,openpyxl.__version__,pd.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
