# code/review/delivery.py
"""Offline file-integrity checks. Do not treat successful parsing as scientific validation."""
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import ast
import csv
import gzip
import hashlib
import json
import os
import subprocess
import sys

from PIL import Image
import pyarrow.parquet as pq
import pymupdf

ROOT=Path(__file__).resolve().parents[2]
TREES="code environments investigations literature logs manifests memory paper results reviews verification".split()


def read_csv(file):
    with file.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def validate(file):
    rel=file.relative_to(ROOT)
    ext=file.suffix.lower()
    if file.is_symlink():raise RuntimeError(f"Symlink: {rel}")
    if not file.stat().st_size and ext!=".log":raise ValueError(f"Empty product: {rel}")
    if ext==".py":
        ast.parse(file.read_bytes(),filename=str(rel))
    if ext==".sh":
        subprocess.run(["bash","-n",str(file)],check=True)
    if ext==".svg":
        assert ET.parse(file).getroot().tag.endswith("svg")
    if ext==".json":
        json.loads(file.read_text())
    if ext==".png":
        with Image.open(file) as im:
            assert im.format=="PNG" and min(im.size)>0
            im.verify()
    if ext==".parquet":
        f=pq.ParquetFile(file)
        assert f.metadata.num_columns and f.metadata.num_rows>=0
        # Read every column in bounded batches, avoiding implicit row-group projections.
        assert sum(b.num_rows for b in f.iter_batches(16384,use_threads=False))==f.metadata.num_rows
    if ext==".gz":
        with gzip.open(file,"rb") as f:
            while f.read(1024*1024): pass
    if ext in (".zip",".npz",".docx",".xlsx"):
        with ZipFile(file) as z:
            assert z.testzip() is None and z.namelist()
    return ext


def safe_check(path):
    try:
        return validate(path)
    except Exception as err:
        print("Invalid",path.relative_to(ROOT),repr(err)[:300],flush=True)
        return "FAILED"


def check_pdf(file):
    with pymupdf.open(file) as d:
        assert d.page_count>0 and not d.needs_pass
        for page in d:
            assert min(page.rect.width,page.rect.height)>0
            pix=page.get_pixmap(matrix=pymupdf.Matrix(.25,.25),colorspace=pymupdf.csGRAY)
            if min(pix.samples)==max(pix.samples):print("Review apparently blank page",file,page.number+1)
        return d.page_count


def verify_records(files):
    for parent in ["investigations/contacts","investigations/noncg","reviews/histone_overlap","reviews/audit_contacts"]:
        with (ROOT/parent/"SHA256SUMS").open() as f:
            rows=f.read().splitlines()
        for row in rows:
            expected,filename=row.split("  ",1)
            file=(ROOT/parent/filename).resolve()
            assert file.is_relative_to(ROOT/parent)
            with file.open("rb") as data:
                assert hashlib.file_digest(data,"sha256").hexdigest()==expected,filename
        print("Verified",len(rows),parent,"published checksums")
    src=ROOT/"investigations/polycomb"
    table=read_csv(src/"results/records/sync.tsv")
    for row in table:
        file=(src/row["path"]).resolve()
        assert file.is_relative_to(src)
        with file.open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest()==row["sha256"],str(file)
    print("Polycomb file inventory confirmed",len(table))
    for fname in ["inputs.tsv","retained_files.tsv"]:
        table=read_csv(ROOT/"manifests"/fname)
        assert all(None not in row and None not in row.values() and "" not in row.values() for row in table)
        print(fname,len(table),"entries, complete fields")
    count=Counter(f.suffix.lower() for f in files if f.stat().st_size==0)
    print("Zero-byte files by type",count)
    assert set(count).issubset({".log"})


def main():
    files=sorted([f for key in TREES for f in (ROOT/key).rglob("*") if f.is_file() or f.is_symlink()])
    print(sys.version,"checking",len(files),"supporting files",flush=True)
    print("Scope",TREES,flush=True)
    with ThreadPoolExecutor(6) as workers:
        kinds=Counter(workers.map(safe_check,files))
    print("File types",kinds,flush=True)
    pdf=[f for f in files if f.suffix.lower()==".pdf"]
    print(len(pdf),"pdfs rendered at reduced scale",sum(check_pdf(x) for x in pdf),"pages",flush=True)
    scripts=[str(f) for f in files if f.suffix.lower()==".r"]
    r=Path(os.environ["MARINER"])/"bin/Rscript"
    expr='for(n in commandArgs(trailingOnly=TRUE)){tryCatch(invisible(parse(n)),error=function(e)stop(n,": ",e$message))}'
    subprocess.run([str(r),"--vanilla","-e",expr,*scripts],check=True)
    print("Parsed",len(scripts),"R scripts")
    verify_records(files)
    assert not kinds["FAILED"]
    print("PASS")


if __name__=="__main__":
    main()
