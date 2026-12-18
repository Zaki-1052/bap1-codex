# investigations/composition/code/align_atlas.py
"""Link the published P56 cerebellar annotations to individual public allC tables."""
from atlas_metadata import *
import gzip

def family(gse):
    f=TMP/f"{gse}_family.soft.gz"
    if not f.is_file():
        uri=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/soft/{f.name}"
        r=requests.get(uri,timeout=90)
        r.raise_for_status()
        assert r.content[:2]==b"\x1f\x8b"
        f.write_bytes(r.content)
    items=[]
    with gzip.open(f,"rt",errors="replace") as h:
        record=None
        for line in h:
            if line.startswith("^"):
                record=None
                if line.startswith("^SAMPLE = "):
                    record=dict(acc=line.split(" = ")[1].strip(),series=gse)
                    items.append(record)
            elif record is not None:
                label,sep,val=line.strip().partition(" = ")
                if label=="!Sample_title":record["cell"]=val
                if label.startswith("!Sample_characteristics_ch1") and val.startswith("cemba_id:"):
                    record["region"]=val.split(":")[1].strip()
                if label.startswith("!Sample_supplementary_file") and val.endswith(".tsv.gz"):
                    assert "allc" in val.lower() and "url" not in record
                    record["url"]=val.replace("ftp://ftp.ncbi","https://ftp.ncbi")
    print(gse,len(items),items[0],flush=True)
    return pd.DataFrame(items)

def main():
    keys=read(TAB/"atlas_series.tsv")
    refs=keys[keys.CB_regions.notna()]
    print(refs[["series","CB_regions","n_samples"]])
    cells=pd.read_csv(CELLINFO,low_memory=False)
    cells=cells[cells.MajorRegion=="CB"].copy()
    assert len(cells)==12291 and cells.cell.is_unique
    print("annotation",CELLINFO,hash_file(CELLINFO),flush=True)
    geo=pd.concat([family(k) for k in refs.series],ignore_index=True)
    print(geo[["region","series"]].value_counts())
    assert geo.cell.is_unique and geo.acc.is_unique
    full=cells.merge(geo,on="cell",how="left",validate="one_to_one")
    print("coverage",full.groupby("CEMBARegion").url.agg(["count","size"]),flush=True)
    assert full.url.notna().mean()>.95
    assert (full.region.dropna()==full.loc[full.region.notna(),"CEMBARegion"]).all()
    write(full,TAB/"CB_cells.tsv.gz")

if __name__=="__main__":
    main()
