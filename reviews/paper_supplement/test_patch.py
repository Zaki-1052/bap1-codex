# reviews/paper_supplement/test_patch.py
"""Check the one-line patch on a private copy of the lab staging script and its local imports."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import sklearn

paper = Path(sys.argv[1])
folder = Path("Supplementary/S1_data_quality_compartments")
f1 = Path("Figure1_domain_remodeling")
patch = Path(__file__).resolve().with_name("stage_s1.patch")
print(sys.version, pd.__version__, sklearn.__version__)
with tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"]) as temp:
    copy = Path(temp)
    local = [folder / "stage_s1_data.py", f1 / "scripts/pc1_diff_loader.py", f1 / "scripts/artifact_mask.py"]
    local += [f1 / "results" / f"compartment_switch_differential_{tp}_25kb.csv" for tp in ["P13", "adult"]]
    for name in local:
        (copy/name).parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(paper/name, copy/name)
    digest = hashlib.sha256((copy/local[0]).read_bytes()).hexdigest()
    print("Input stage SHA256", digest)
    subprocess.run(["patch", "--batch", "--fuzz=0", "-p1", "-i", patch], cwd=copy, check=True)
    print("Changed private copy SHA256",hashlib.sha256((copy/local[0]).read_bytes()).hexdigest())
    subprocess.run([sys.executable, "-u", "stage_s1_data.py"], cwd=copy/folder, check=True)
    assert hashlib.sha256((paper/local[0]).read_bytes()).hexdigest() == digest
    files = sorted((copy/folder/"results").glob("*.csv"))
    assert len(files) == 6 and {p.name for p in files} == {p.name for p in (paper/folder/"results").glob("*.csv")}
    for f in files:
        baseline = paper / folder / "results" / f.name
        orig, current = [pd.read_csv(p) for p in (baseline,f)]
        pd.testing.assert_index_equal(orig.columns,current.columns)
        assert orig.shape == current.shape
        same = f.read_bytes() == baseline.read_bytes()
        print(f.name,orig.shape, "byte-identical",same)
        pd.testing.assert_frame_equal(orig,current,rtol=1e-12,atol=1e-12)
        if f.name in ["S1_pca_adult.csv","S1_pca_P13.csv"]:
            assert orig.iloc[:,0].equals(current.iloc[:,0])
            for axis in ["PC1","PC2"]:
                a, b = orig[axis], current[axis]
                print(axis,"Pearson",a.corr(b),"max abs. coordinate change",np.abs(a-b).max(),
                      "max abs. change allowing axis sign flip",min(np.abs(a-b).max(),np.abs(a+b).max()))
        print("Numerically equal to 1e-12 absolute and relative tolerance.")
print("Temporary copy removed.")
