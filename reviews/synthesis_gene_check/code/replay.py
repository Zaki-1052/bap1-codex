# reviews/synthesis_gene_check/code/replay.py
"""Exercise the small check from a copy containing only the recorded portable inputs."""
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import pandas as pd

here=Path(__file__).resolve().parents[1]
root=here.parents[1]
for doc in sorted(here.glob("*.md")):
    paths=re.findall(r"\]\(([^)]+)\)",doc.read_text())
    for link in paths:
        f=link.split("#")[0]
        assert (doc.parent/f).exists(),(doc.name,link)
    print(doc.name,len(paths),"relative link targets present")
copy=Path(os.environ["TMPDIR"])/"readback"/"research"
assert not copy.exists()
dest=copy/here.relative_to(root)
dest.mkdir(parents=True)
shutil.copytree(here/"code",dest/"code")
shutil.copytree(here/"results",dest/"results")
for manifest in sorted((here/"results").glob("*_inputs.tsv")):
    d=pd.read_csv(manifest,sep="\t")
    for item in d[d.root=="research"].itertuples():
        file=copy/item.path
        if not file.exists():
            file.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(root/item.path,file)
print("portable copy",copy,"bytes",sum(p.stat().st_size for p in copy.rglob("*") if p.is_file()))
subprocess.run([sys.executable,"-I",str(dest/"code/verify.py")],cwd=copy,check=True)
print("portable review copy passed, removing reproducible temporary copy")
shutil.rmtree(copy)
