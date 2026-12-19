# research/reviews/opus_audit/upstream/code/temporal_fullpairs.py
"""Rerun O2 (investigations/temporal_order/code/temporal.py, unchanged, imported) with the P12
H2AK119ub and H3K27ac libraries read from FULL-PAIR fragment files instead of the half-pair files
made by research/code/opus/bam_fragments.py (which keeps only read-1 records with TLEN>0).
Full-pair files (pairs.cpp route, same lab BAMs):
  H2AK119ubEarly*  work/scratch/opus/other_assays/fragments/
  H3K27acEarly*    work/retained/fragments/original/
Adult libraries are unchanged (Astra public-read parquets). Outputs go to results/temporal_fullpairs/.
"""
import importlib.util
from pathlib import Path

SRC = Path("/data2/codex/research/investigations/temporal_order/code/temporal.py")
spec = importlib.util.spec_from_file_location("temporal", SRC)
T = importlib.util.module_from_spec(spec)
spec.loader.exec_module(T)

FULL = {"H2AK119ubEarly": Path("/data2/codex/work/scratch/opus/other_assays/fragments"),
        "H3K27acEarly": Path("/data2/codex/work/retained/fragments/original")}
T.OUT = Path(__file__).resolve().parents[1] / "results" / "temporal_fullpairs"
_orig_libraries = T.libraries


def libraries():
    df = _orig_libraries()
    for pre, d in FULL.items():
        sel = df.name.str.startswith(pre)
        df.loc[sel, "path"] = [str(d / f"{n}.parquet") for n in df.loc[sel, "name"]]
    for p in df.path:
        if not Path(p).exists():
            raise FileNotFoundError(p)
    print(df[["name", "path"]].to_string(index=False), flush=True)
    return df


T.libraries = libraries

if __name__ == "__main__":
    T.main()
