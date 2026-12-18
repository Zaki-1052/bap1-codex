# investigations/composition/code/atlas_metadata.py
"""Obtain only public accession metadata for published whole-brain single-nucleus methylomes."""
import re
import time
import requests
from common import *

HERE=Path(__file__).resolve().parents[1]
TAB=HERE/'results'
TMP=W/'downloads/atlas'
LARGE=W/'retained/atlas'
SCRATCH=W/'scratch/atlas'
for d in (TAB,TMP,LARGE,SCRATCH): d.mkdir(parents=True,exist_ok=True)
CELLINFO=M/"biomodal/non_cg_analysis/comparison/41586_2023_6805_MOESM5_ESM.csv"

def get_geo(key,targ):
    f=TMP/f'{key}_{targ}.txt'
    if not f.is_file():
        for attempt in range(3):
            try:
                r=requests.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",params=dict(acc=key,targ=targ,form="text",view="full"),timeout=(12,120))
                r.raise_for_status()
                assert r.text.startswith("^SERIES" if targ=="self" else "^SAMPLE")
                f.write_bytes(r.content)
                time.sleep(1)
                break
            except (AssertionError,requests.RequestException) as e:
                print('retry',key,targ,str(e)[:160],flush=True)
                if attempt==2:raise
                time.sleep(4+attempt*5)
    return f.read_text()

def locate():
    s=get_geo("GSE213262","self")
    ids=re.findall(r"^!Series_overall_design = (GSE[0-9]+)",s,re.M)
    assert len(ids)==len(set(ids))==60
    rec=[]
    for k in ids:
        y=get_geo(k,"self")
        title=re.findall(r"^!Series_title = (.*)",y,re.M)[0]
        reg=re.findall(r"\b(?:14B|15B|16A|17A|18A)\b",title)
        print(k,title.split('[')[-1],reg,flush=True)
        rec.append(dict(series=k,title=title,CB_regions=",".join(reg),n_samples=y.count("!Series_sample_id")))
    write(pd.DataFrame(rec),TAB/"atlas_series.tsv")

if __name__=="__main__":
    locate()
