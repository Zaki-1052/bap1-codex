# verification/test_download.py
"""Test check.py with only the 17 portable input files in a new copy and one negative-control label swap."""
import os
import subprocess
import shutil
from pathlib import Path
import sys
import tempfile
import hashlib
import csv

SOURCE=Path(__file__).resolve().parent.parent


def digest(file):
    with file.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def main():
    scratch=Path(os.environ["WORK"])/"scratch"
    with tempfile.TemporaryDirectory(dir=scratch,prefix="verify_download_") as folder:
        destination=Path(folder)
        script=SOURCE/"verification/check.py"
        print("Program",script,digest(script),flush=True)
        files=(SOURCE/"verification/inputs.sha256").read_text().splitlines()
        assert len(files)==17
        size=0
        for line in files:
            expected,name=line.split("  ",1)
            src=SOURCE/name
            dst=destination/name
            assert dst.resolve().is_relative_to(destination) and src.resolve().is_relative_to(SOURCE)
            dst.parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(src,dst)
            assert digest(dst)==expected
            size+=dst.stat().st_size
        shutil.copyfile(script,destination/"verification/check.py")
        env={"LANG":"C.UTF-8","HOME":folder,"TMPDIR":folder,"PATH":str(Path(sys.executable).parent)}
        cmd=[sys.executable,"-I","-B","verification/check.py","--files"]
        print("Using only",size,"bytes across",len(files),"inputs in an isolated directory.",flush=True)
        p=subprocess.run(cmd,env=env,cwd=destination,check=True,capture_output=True,text=True)
        assert "PASS 174" in p.stdout
        print(p.stdout,flush=True)
        restored=[line.split(" ",1)[1].replace(" ","  ",1) for line in p.stdout.splitlines() if line.startswith("INPUT ")]
        assert restored==files
        # Deliberately change only the temporary *copy*. A checksum failure alone
        # would not verify detection of inconsistent assay labels.
        f=destination/"investigations/cohorts/results/deep_EM_evoC.tsv"
        with f.open() as handle:
            rows=list(csv.DictReader(handle,delimiter="\t"))
        changed=0
        for row in rows:
            if row["em_sample"] in ["ctrl_M1","mut_M1"]:
                row["em_sample"]="mut_M1" if row["em_sample"]=="ctrl_M1" else "ctrl_M1"
                changed+=1
        assert changed==6
        with f.open("w") as handle:
            writer=csv.DictWriter(handle,fieldnames=rows[0].keys(),delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        neg=subprocess.run(cmd,env=env,cwd=destination,capture_output=True,text=True)
        print("Negative control response",neg.returncode,neg.stderr.splitlines()[-3:])
        assert neg.returncode!=0 and "assert tag==" in neg.stderr and "AssertionError" in neg.stderr
        print("PASS retrieved filenames, numerical calculations, and rejection of altered EM labels.")
    print("Private disposable copy removed.")


if __name__=="__main__":
    main()
