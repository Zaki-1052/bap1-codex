# research/reviews/opus_audit/seacr_adult/verify/sheet_versions.py
"""Do the alternative adult sample sheets (v3, peaksonly, peakonly) name the same 6-column SEACR files as the
*_instance.csv sheets the auditor tested? Read only.
Run: /data2/codex/work/environments/astra/bin/python -I sheet_versions.py > logs/sheet_versions.log 2>&1"""
import csv
import datetime as dt
import glob
import os

D = "/data2/rs_256/workdir/DPA/samplesheets"
REF = {"K119ub": "K119ubsamples_instance.csv", "K27ac": "K27acsamples_instance.csv", "K27me3": "K27me3samples_instance.csv"}
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] start", flush=True)
tested = set()
for mark, ref in REF.items():
    with open(f"{D}/{ref}", encoding="utf-8-sig") as fh:
        refrows = {r["SampleID"]: r["Peaks"].strip() for r in csv.DictReader(fh)}
    tested |= set(refrows.values())
    for f in sorted(glob.glob(f"{D}/{mark}samples*.csv")):
        b = os.path.basename(f)
        if "P12" in b:
            continue
        with open(f, encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
        mtime = dt.datetime.fromtimestamp(os.path.getmtime(f), dt.timezone.utc).strftime("%Y-%m-%d")
        if "Peaks" not in rows[0]:
            print(f"{b}\tmodified {mtime}\t{len(rows)} rows\tno Peaks column (BAM-only sheet; peaks supplied separately)")
            continue
        peaks = [r.get("Peaks", "").strip() for r in rows]
        n_tested = sum(p in tested for p in peaks)
        print(f"{b}\tmodified {mtime}\t{len(rows)} rows\tPeaks already tested by auditor: {n_tested}/{len(rows)}")
        for r, p in zip(rows, peaks):
            if p not in tested:
                print(f"    untested: {r.get('SampleID')}\t{p}\t(exists={os.path.exists(p)})")
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] done", flush=True)
