#!/usr/bin/env python
# research/investigations/perturbation_rna/background_manifest.py
"""Recover the 14 published normal TRAP input and non-electroporated IP libraries."""
from pathlib import Path
import re
import pandas as pd
from metadata import efetch, SOURCE, RESULT


def main():
    metadata=pd.read_table(SOURCE)
    metadata=metadata.loc[metadata.series.eq("GSE339044") &
                          ~metadata.title.str.contains("FANS|syncTRAP")].copy()
    assert len(metadata)==14
    metadata["assay"]="TRAP_background"
    metadata["rep"]=metadata.title.str.extract(r", rep(\d+)$").astype(int)
    metadata["condition"]=metadata.title.map(lambda x: ("d4" if "CD1-P10" in x else "d8")+
                                  ("_nogfp_IP" if ", IP," in x else "_input"))
    metadata["electroporated_input"] = metadata.title.str.contains("IVE")
    assert metadata.groupby("condition").size().to_dict()=={
        "d4_input":4,"d4_nogfp_IP":3,"d8_input":4,"d8_nogfp_IP":3}
    root=efetch(metadata.run_accession.tolist(),RESULT/"sra_background.xml")
    files=[]
    for item in root.findall(".//EXPERIMENT_PACKAGE"):
        sample=item.findtext("./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']")
        for run in item.findall("./RUN_SET/RUN"):
            accession=run.attrib["accession"]
            row=dict(run_accession=accession,sample_check=sample,spots=int(run.attrib["total_spots"]),
                     bases=int(run.attrib["total_bases"]))
            original=sorted((entry.attrib for entry in run.iter("SRAFile") if entry.attrib.get("supertype")=="Original"),
                            key=lambda value:value["filename"])
            row["n_originals"]=len(original)
            for j,obj in enumerate(original,1):
                for key in ("filename","md5","size","url"):
                    row[f"{key}{j}"]=obj.get(key,"")
            norm=[entry.attrib for entry in run.iter("SRAFile") if entry.attrib.get("semantic_name")=="SRA Normalized"]
            assert len(norm)==1
            for key in ("filename","md5","size","url"):
                row[f"archive_{key}"]=norm[0].get(key,"")
            files.append(row)
    out=metadata.merge(pd.DataFrame(files),on="run_accession",validate="one_to_one")
    assert len(out)==14 and out.sample_check.eq(out.sample_accession).all()
    assert out.read_count.eq(out.spots).all() and out.base_count.eq(out.bases).all()
    assert out.library_layout.eq("PAIRED").all()
    out.to_csv(RESULT/"sample_manifest_background.tsv",sep="\t",index=False)
    print(out[["run_accession","title","condition","electroporated_input"]].to_string(index=False))


if __name__=="__main__":
    main()
