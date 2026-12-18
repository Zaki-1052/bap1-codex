# investigations/development/code/list_geo.py
"""Record public GEO series metadata, ensuring resource availability precedes analysis."""
import sys,os
from pathlib import Path
import re
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urljoin
import requests
from common import *

GEO=W/"downloads/geo"
HERE=Path(__file__).resolve().parents[1]
def get_series(gse):
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/"
    r=requests.get(url,timeout=(10,60))
    r.raise_for_status()
    links=[e for e in r.text.splitlines() if 'href="'+gse in e]
    files=[dict(url=urljoin(url,re.search(r'href="([^"]+)"',l).group(1)),display_size=l.split()[-1]) for l in links]
    assert files,gse
    write(pd.DataFrame(files),HERE/"results"/f"{gse}_files.tsv")
    print(gse,len(files),[(a['url'].split('/')[-1],a["display_size"]) for a in files[:5]],flush=True)
    soft=requests.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",params=dict(acc=gse,targ="self",form="text",view="full"),timeout=(10,60))
    soft.raise_for_status()
    assert soft.text.startswith("^SERIES = "+gse)
    (GEO/f"{gse}.soft").write_bytes(soft.content)
    print(gse,[l for l in soft.text.splitlines() if l.startswith(("!Series_title","!Series_pubmed_id","!Series_type"))],flush=True)

if __name__=="__main__":
    GEO.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(get_series,sys.argv[1:]))
