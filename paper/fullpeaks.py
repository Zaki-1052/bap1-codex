# paper/fullpeaks.py
"""Check the downloaded full peaks and provide uncapped comparisons at both ages.

The geometry script also evaluates the larger all-tests population in the adult DiffBind export.
"""
from pathlib import Path
import argparse
import os
import pandas as pd
import numpy as np
from read_sources import HERE, CHROMS, MARKS, identity
from geometry import BED, REVIEW, counts, hits

CODE = {"up": 1, "down": -1, "invariant": 0}
SORT = ["chrom", "start", "end", "label"]
SUPP = REVIEW.parent / "paper_supplement"


def get_bed(path, expected, sign, files):
    raw = pd.read_table(path, header=None, usecols=[0, 1, 2], names=BED)
    assert raw.start.ge(1).all() and raw.end.ge(raw.start).all()
    z = raw.loc[raw.chrom.isin(CHROMS)].copy()
    assert not z.duplicated(BED).any()
    z["label"] = CODE[sign]
    ref = expected[expected.label == CODE[sign]]
    def keys(v):
        return set(v[SORT].itertuples(index=False, name=None))
    assert len(ref) == len(z) and keys(ref) == keys(z), path
    files.append(dict(**identity(path), rows=len(raw), autosomes=len(z), label=sign,
                      raw_coordinates_matching_DiffBind=len(ref),
                      plus_one_start_matches=len(keys(z.assign(start=z.start+1)) & keys(ref))))
    return z


def prepare(out, paper, repos, cache):
    ref = paper / "reference"
    short = repos / "early-modality/data"
    files = []
    books = []
    intervals = []
    for age in ["P12", "adult"]:
        for key, name in MARKS.items():
            if key == "ATAC" and age == "P12":
                continue
            info = identity(ref / "diffbind/fullpeak_diffbind" / f"{age}_{name}_annotated.xlsx")
            if age == "P12":
                src = cache / (info["sha256"]+".parquet")
                x = pd.read_parquet(src)
            else:
                x = pd.read_parquet(HERE/"evidence"/f"{key}.parquet")
                meta = pd.read_table(HERE/"evidence/workbook_inputs.tsv")
                assert info["sha256"] in set(meta.sha256)
            x = x.loc[x.Peak_Chr.isin(CHROMS)].reset_index(drop=True)
            assert not x[["Fold","FDR"]].isna().any().any()
            assert (((x.Conc_mut-x.Conc_ctrl)*x.Fold > 0) | (x.FDR >= .05)).all()
            xy = x[["Peak_Chr","Peak_Start","Peak_End"]].set_axis(BED, axis=1).copy()
            xy["label"] = np.where(x.FDR < .05, np.sign(x.Fold), 0).astype(int)
            assert not xy.duplicated(BED).any()
            books.append(dict(**info, selected_rows=len(xy), assay=key, stage=age))
            b = []
            for sign, label in CODE.items():
                lab = ref / f"peaks/consensus/{age}_DPA/fullpeak_summits/{age}_{name}_fullpeak_{sign}.bed"
                if sign != "invariant":
                    get_bed(lab, xy, sign, files)
                # Prefer the local full-width series with all three strata when present.
                if key in ["K27ac","K27me3"]:
                    stem = ("P12_H3" if age == "P12" else "") + key
                    local = short / f"fullpeak/{stem}_fullpeak_{sign}.bed"
                    v = get_bed(local, xy, sign, files)
                elif key == "K119ub" and age == "adult":
                    local = short / f"PI/adult/K119ub_fullpeak_{sign}.bed"
                    v = get_bed(local, xy, sign, files)
                else:
                    v = xy.loc[xy.label == label].copy()
                b.append(v)
            peaks = pd.concat(b, ignore_index=True)
            assert len(peaks) == len(xy) and not peaks.duplicated(BED).any()
            peaks.start -= 1
            intervals.append(peaks.assign(stage=age, assay=key))
    for f in [*files, *books]:
        assert identity(Path(f["path"]))["sha256"] == f["sha256"]
    pd.DataFrame(files).to_csv(out/"bed_sources.tsv", sep="\t", index=False)
    p = pd.concat(intervals, ignore_index=True).sort_values(["stage","assay","chrom","start","end"])
    assert (p.end > p.start).all()
    print("Verified", len(files), "BEDs and", len(books), "Output sheets.", len(p), "distinct assay-interval records")
    print("Local fullpeak directory", sum(f["autosomes"] for f in files if "/data/fullpeak/" in f["path"]),
          "autosomal intervals in the twelve files")
    p.to_parquet(out/"inputs.parquet", index=False)
    pc = ref/"homer/P13_compartments.txt"
    pc_info = identity(pc)
    t = pd.read_table(pc, usecols=[1, 2, 3, 19, 20, 21, 22, 23, 24, 25, 27]).rename(columns={"seqnames":"chrom"})
    t = t.loc[t.chrom.isin(CHROMS)].copy()
    c = t[[name for name in t if "/ctrl_M" in name]].mean(axis=1)
    m = t[[name for name in t if "/mut_M" in name]].mean(axis=1)
    np.testing.assert_allclose(m-c, t.Difference, atol=1e-8)
    assert t["p.adj"].notna().all() and (t.end-t.start == 25000).all()
    t[BED].assign(A_cmpt_P13=c>0, B_cmpt_P13=c<0,
                  PC1_up_P13=(t["p.adj"]<.05)&(m>c), PC1_down_P13=(t["p.adj"]<.05)&(m<c)).to_parquet(
                      out/"early_bins.parquet", index=False)
    assert identity(pc) == pc_info
    pd.DataFrame([*books,pc_info]).to_csv(out/"sources.tsv", sep="\t", index=False)


def targets(out):
    t = pd.read_parquet(HERE/"evidence/paper_targets.parquet")
    mask = t.loc[t.target=="mask",BED]
    bins = pd.read_parquet(out/"early_bins.parquet")
    clean = bins.loc[~hits(bins,mask)]
    early = {k:clean.loc[clean[k],BED] for k in clean if k.endswith("_P13")}
    assert len(early) == 4
    sizes = pd.read_table(SUPP/"mask.tsv").set_index("target")
    for k,y in early.items():
        assert len(y)==sizes.loc[k,"clean_bins"]
    adult = {k:g[BED] for k,g in t[t.target!="mask"].groupby("target")}
    loops = pd.read_table(REVIEW/"loops/adult_refits.tsv.gz")
    x = loops[loops.rule == "finest"]
    assert len(x)==38066 and x.cluster.is_unique
    arms = pd.concat([x[["chr"+k,"start"+k,"end"+k,"direction"]].set_axis(BED+["direction"],axis=1)
                      for k in ["1","2"]], ignore_index=True)
    arms = arms.loc[~hits(arms,mask)]
    fine = {}
    for key,value in [("up","up_in_mutant"),("down","down_in_mutant"),("invariant","non_significant")]:
        fine["loops_"+key] = arms.loc[arms.direction==value,BED].drop_duplicates()
    return mask,early,adult,fine


def calculate(out):
    mask,early,adult,fine = targets(out)
    p = pd.read_parquet(out/"inputs.parquet")
    checks = []
    kept = []
    widths = []
    for (age, assay), u in p.groupby(["stage","assay"]):
        d = u.loc[~hits(u,mask)].reset_index(drop=True)
        width = d.end-d.start
        widths.append(dict(stage=age, assay=assay, n=len(u), clean=len(d), above_10kb=(width>10000).sum(),
                           median=width.median(), maximum=width.max()))
        # BED4 includes all matched autosomal intervals and their label. A below-cutoff row is still tested.
        bed = u[BED+["label"]].copy()
        bed.label = bed.label.map({1:"up",-1:"down",0:"below_cutoff"})
        bed.to_csv(out / f"{age}_{MARKS[assay]}.bed.gz", sep="\t", index=False, header=False,
                   compression={"method":"gzip", "mtime":0})
        results = {}
        streams = [("early",early)] if age=="P12" else [("paper", adult),("finest",fine)]
        for rule, inputs in streams:
            for name, y in inputs.items():
                v = hits(d,y)
                results[rule+"_"+name] = v
                for label in [-1,1]:
                    info = counts(d,label,v)
                    checks.append(dict(panel="S1F" if age=="P12" else "2E" if name.startswith("loops") else "1C",
                        stage=age, rule=rule, query=assay+("_up" if label==1 else "_down"), target=name, **info))
        kept.append(d.assign(**results))
    pd.DataFrame(widths).to_csv(out/"widths.tsv", sep="\t", index=False)
    pd.concat(kept, ignore_index=True).to_parquet(out/"membership.parquet", index=False)
    all_tests = pd.DataFrame(checks)
    assert len(all_tests) == 120
    prior = pd.read_table(HERE/"evidence/peak_geometry.tsv")
    prior = prior[(prior.source=="paper")&(prior["shape"]=="full")]
    paired = prior.merge(all_tests[all_tests.rule=="paper"], on=["query","target"], validate="1:1")
    assert len(paired)==72
    for name in ["hits","n","other_hits","others","log2OR","lo","hi"]:
        np.testing.assert_allclose(paired[name+"_x"], paired[name+"_y"], rtol=0, atol=1e-8)
    # Compare these widths with the capped study using the same paper workbook rows and loop definitions.
    other = pd.read_table(HERE/"evidence/peak_geometry.tsv")
    cap = other[(other.source=="paper")&(other["shape"]=="cap")]
    cap2 = pd.read_table(SUPP/"estimates.tsv")
    link = pd.concat([cap,cap2])[["query","target","log2OR"]].rename(columns={"log2OR":"cap_log2OR"})
    full = all_tests[all_tests.rule!="finest"].merge(link, on=["query","target"],validate="1:1")
    assert len(full)==96
    for k,z in full.groupby("panel"):
        print(k,len(z),"sign changes from cap to full",(z.log2OR*z.cap_log2OR<0).sum(),
              "max absolute log2 odds difference",abs(z.log2OR-z.cap_log2OR).max())
    print(all_tests[(all_tests["query"].isin(["K27ac_down","K119ub_up","K27ac_up"])) &
                    all_tests["target"].isin(["loops_up","loops_down","A_cmpt","A_cmpt_P13"])].to_string(index=False))
    all_tests.to_csv(out/"effects.tsv", sep="\t", index=False, float_format="%.12g")
    full.to_csv(out/"compared_with_cap.tsv", sep="\t", index=False, float_format="%.12g")


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", type=Path, default=Path("/data2/rs_256/hic/cool/paper"))
    ap.add_argument("--repos", type=Path, default=Path(os.environ.get("REPOS","repos")))
    ap.add_argument("--cache", type=Path, default=Path(os.environ.get("WORK","work"))/"scratch/paper_supplement")
    ap.add_argument("--out", type=Path, default=HERE/"fullpeaks")
    ap.add_argument("--prepare",action="store_true")
    opts = ap.parse_args()
    opts.out.mkdir(exist_ok=True, parents=True)
    if opts.prepare:
        prepare(opts.out,opts.paper,opts.repos,opts.cache)
    calculate(opts.out)
