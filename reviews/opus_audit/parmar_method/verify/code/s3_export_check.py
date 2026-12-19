# research/reviews/opus_audit/parmar_method/verify/code/s3_export_check.py
# Independent export of Parmar et al. 2025 S3 Table sheets (downloaded by this verifier,
# md5 5426228a6172cd1039fbb778bbc5d2f1) and coordinate checks:
#   - which "3B" sheet (early or late peak regions) shares coordinates and row order with "3D"/"S5B";
#   - whether the 3D coordinates equal the lab BED 220310index29H3K27me3LatePeakRegions.bed (start+1).
# Usage: python -I s3_export_check.py <s003.xlsx> <out_dir>
import sys
from pathlib import Path
import pandas as pd
import openpyxl

xl, out = sys.argv[1], Path(sys.argv[2])
wb = openpyxl.load_workbook(xl, read_only=True)
sheets = {}
for name in ["3B early peak regions", "3B late peak regions", "3D", "S5B"]:
    rows = list(wb[name].iter_rows(values_only=True))
    hdr = [h for h in rows[0] if h is not None]
    df = pd.DataFrame([r[:len(hdr)] for r in rows[1:] if r[0] is not None], columns=hdr).rename(columns={"Coordinates": "Coordinate"})
    sheets[name] = df
    df.to_csv(out / f"S3_{name.replace(' ', '_')}.tsv.gz", sep="\t", index=False, compression="gzip")
    print(f"{name}: {len(df)} rows, columns {hdr}")

c3d = sheets["3D"].Coordinate
for k in ["3B early peak regions", "3B late peak regions", "S5B"]:
    c = sheets[k].Coordinate
    same_order = len(c) >= len(c3d) and (c.iloc[:len(c3d)].values == c3d.values).all()
    print(f"3D vs {k}: same row order on first {len(c3d)} rows: {same_order}; "
          f"set overlap {len(set(c3d) & set(c))}/{len(set(c3d))}")

bed = pd.read_csv("/data2/rs_256/hic/cool/mariner_hi-c/peaks/old/other/220310index29H3K27me3LatePeakRegions.bed",
                  sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
for shift in (0, 1):
    keys = set(bed.chrom + ":" + (bed.start + shift).astype(str) + "-" + bed.end.astype(str))
    for k in ["3D", "S5B", "3B early peak regions", "3B late peak regions"]:
        c = set(sheets[k].Coordinate)
        print(f"late BED (start+{shift}) vs {k}: {len(c & keys)}/{len(c)} sheet coords in BED; BED rows {len(keys)}")
