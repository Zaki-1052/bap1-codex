# code/review/grant_materials.py
"""Check the assay identities and scope of candidate grant materials without treating pilots as cohorts."""
import os
import re
import sys
import openpyxl
import pysam
import pyBigWig
from common import R,W,L,N,P,AUTO,LENGTHS,Path,pd,read,hash_file,write

OUT = R/"manifests"
RECORDS = Path(os.environ.get("RECORDS",W/"downloads/lab_records"))
FILES = {
    "F0A4HR10D38":"e5b55f44e309ded982786900f3e671e506da21853b2b8cf30c9f6a66739a3aaa",
    "F0AKN123DB6":"7d301926b802f7472f94524bf5f264ec4869d585000f77732409b063e4e0e9cd",
    "F0BUUDKQQLA":"de5dc229a8caa689777a0685b5113e8b2c76573be6f404b742baf706b98906fa",
}


def sheet(key,tab):
    f=RECORDS/(key+".xlsx")
    assert hash_file(f)==FILES[key]
    print(key,FILES[key])
    book=openpyxl.load_workbook(f,read_only=True,data_only=True)
    result=list(book[tab].values)
    book.close()
    return result


def sample_sheets():
    mix=sheet("F0A4HR10D38","Sheet1")
    runs=sheet("F0AKN123DB6","Sample Information")
    batch=sheet("F0BUUDKQQLA","Sample Information")
    notes={r[2].strip():(i,str(r[1] or "").strip()) for i,r in enumerate(mix,1)
           if "Bap1Emx1" in str(r[2])}
    emx=pd.DataFrame([dict(sample=v[0].strip(),mix_row=notes[v[0].strip()][0],
                           note=notes[v[0].strip()][1],manifest_row=i,assay=v[3]) for i,v in enumerate(runs,1)
                      if "Bap1Emx1" in str(v[0])])
    assert len(emx)==len(notes)==12 and set(emx["sample"])==set(notes)
    assert emx.assay.str.contains("Stranded Total RNA").all() and emx.note.eq("TOO LOW").sum()==4
    assert emx["sample"].str.contains("ctrl").sum()==emx["sample"].str.contains("mut").sum()==6
    write(emx,OUT/"emx_labels.tsv")
    fastqs=sorted((L/"fastq").glob("260812_index_*_001.fastq.gz"))
    names=[dict(label=re.sub(r"\s+","_",r[0].strip()),row=i,series=r[1],protocol=r[3])
           for i,r in enumerate(batch,1) if str(r[0]).strip().startswith("260812 ")]
    assert len(names)==12 and len(fastqs)==48
    mapped=[]
    for item in names:
        h=[f for f in fastqs if f.name.startswith(item["label"]+"_")]
        assert len(h)==4 and all(f.stat().st_size>0 for f in h)
        keys={re.fullmatch(item["label"]+r"_S\d+_L(\d+)_R(\d)_001.fastq.gz",f.name).groups() for f in h}
        assert keys=={("004","1"),("004","2"),("005","1"),("005","2")}
        mapped.extend(dict(**item,filename=f.name,bytes=f.stat().st_size) for f in h)
    assert len({e["filename"] for e in mapped})==48
    write(pd.DataFrame(mapped),OUT/"prc1_batch.tsv")
    print("12 Emx1 labels verified as RNA, 12 CJF37 labels with two lanes and both mates.")


def pilot_files():
    tracks=read(OUT/"chromatin_tracks.tsv")
    group=tracks[tracks.mark.eq("ctcf")]
    assert group.groupby(["batch","condition"]).size().tolist()==[1,1,1,1]
    paths=[(N/f,"ctcf") for f in group.relative]
    paths.extend((f,"inhibition") for f in sorted(N.glob("sorted_2508*_*norm_rnorm.bw"))
                 if re.search(r"_noRx_|_PRC1inhibit_",f.name))
    paths.extend((f,"DNMT3A") for f in sorted(N.glob("*Bap1*DNMT3A*.bw")))
    print(pd.Series([tag for f,tag in paths]).value_counts())
    rows=[]
    for f,tag in paths:
        bw=pyBigWig.open(str(f))
        assert bw.isBigWig() and all(bw.chroms(c)==LENGTHS[c] for c in AUTO)
        raw=bw.stats("chr1",10000000,11000000,exact=True)[0]
        assert raw is not None
        rows.append(dict(group=tag,path=str(f),bytes=f.stat().st_size,sha256=hash_file(f),chr1_10_11Mb=raw))
        bw.close()
    write(pd.DataFrame(rows),OUT/"pilot_tracks.tsv")
    meta=read(R/"investigations/fragments/results/public_metadata.tsv").set_index("run_accession")
    obs=[]
    for f in sorted((L/"workdir/aligned.aug10/sorted/P12").glob("*K119ub*.bam")):
        key=re.search(r"_early_(ctrl|mut)_(\d)_H2AK119ub_",f.name)
        assert key
        expected="H2AK119ubEarly"+key.group(1).title()+key.group(2)
        with pysam.AlignmentFile(f,"rb") as b:
            assert b.has_index()
            run=next(b.fetch(until_eof=True)).query_name.split(".")[0]
        obs.append(dict(path=str(f),run=run,name=meta.loc[run,"public_name"],by_filename=expected))
    q=pd.DataFrame(obs)
    print(q[["run","name","by_filename"]])
    assert q.run.nunique()==8 and (q.name==q.by_filename).all()
    write(q,OUT/"early_ub_identity.tsv")


def limited_search():
    # Names only. Exclude unrelated trees. Never interpret a name search as lab-wide absence.
    keywords={"Emx1":r"251216|Emx1|Sun1|forebrain|INTACT","Dnmt3a":r"Dnmt3",
              "human":r"NGN2|L49P|H169R|Leu49|His169|Kury|iPSC|iNeuron|Bap1.*human|human.*Bap1"}
    dirs=("fastq","atac_fastq","human_fastq","human_workdir","workdir/aligned.aug10","workdir/DPA/samplesheets",
          "atac_workdir/aligned.aug10","genomewide_plots","normalization","rnaseq","emseq_fastq","emseq_workdir")
    paths=[p/d for p in [Path("/data/rs_256"),L,Path("/media/rs_256")] for d in dirs]
    paths += [P/d for d in ("bigwig","early-tp","sdsc","hic","new","quant_CG_adult")]
    records=[]
    def fail(e):raise e
    for root in paths:
        if not root.is_dir():continue
        n=0
        counts=dict.fromkeys(keywords,0)
        for _,subdirs,files in os.walk(root, followlinks=False,onerror=fail):
            subdirs[:]=[f for f in subdirs if not f.startswith(".") and f not in ["preflight","bioinfo-resources"]]
            for f in files:
                n+=1
                for k,v in keywords.items():
                    if re.search(v,f,re.I):
                        counts[k]+=1
        records.append(dict(directory=str(root),files=n,**counts))
    print("Name matches by limited scope",pd.DataFrame(records).sum(numeric_only=True))
    print(pd.DataFrame([r for r in records if sum(r[k] for k in keywords)]))
    write(pd.DataFrame(records),OUT/"grant_search.tsv")


if __name__=="__main__":
    print(sys.version,pd.__version__,openpyxl.__version__,pysam.__version__,pyBigWig.__version__)
    sample_sheets()
    pilot_files()
    limited_search()
    print("PASS")
