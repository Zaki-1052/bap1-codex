# verification/check.py
"""Read-only check of the main Bap1 claims using files in the downloaded research project.

Run python verification/check.py from the research directory.
No network, external genomic files or workspace variables are required.
"""
from pathlib import Path
from itertools import product
from zipfile import ZipFile
import hashlib
import json
import os
import sys

# Single-threaded BLAS is more efficient here and avoids oversubscription.
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd
import pyarrow as pa
import scipy
from scipy.stats import t

if not __debug__:
    raise RuntimeError("Checks need Python assertions. Remove -O or PYTHONOPTIMIZE.")

DIR = Path(__file__).resolve().parent
ROOT = DIR.parent
STUDIES = ROOT / "investigations"
CHECKED = set()
CHROM = np.arange(1,20)
ARMS = ["KR","Ac","KR_minus_Ac"]


def path(file):
    p = ROOT/file
    assert p.is_file() and p.resolve().is_relative_to(ROOT)
    CHECKED.add(p)
    return p


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def result(study, name, **kwargs):
    return pd.read_table(path(f"investigations/{study}/results/{name}"), **kwargs)


def near(actual, wanted, tol=2e-8):
    np.testing.assert_allclose(actual, wanted, rtol=0, atol=tol, equal_nan=False)


def summarize(v):
    """Entry zero uses all autosomes. Other entries each omit the indicated chromosome."""
    half = t.ppf(.975,18)*np.sqrt(18)*np.std(v[1:])
    return np.array([v[0], v[0]-half, v[0]+half])


def tab_check(frame, calculated):
    """Compare to the stored point and 95% genomic interval on the same scale."""
    assert len(frame)==1
    near(summarize(calculated),frame[["value","lo","hi"]].to_numpy()[0])


def assignment_order(lib):
    design = result("regulatory_dna","calibration_gain_quadratic.tsv").set_index("name")
    for e,a,sex in product([1,2],[1,2],"FM"):
        d = design.loc[f"gain_quadratic_{e}{a}_{sex}"]
        age = lib.stage.eq("P12")
        first = lib.condition.eq("control")
        young = lib.sample_id.str.endswith("-"+str(e))
        chosen = first & ((age & young)|(~age & lib.batch.eq(a)))
        assert set(lib.index[chosen])==set(int(i) for i in d.selection.split(","))
        same = lib.sex.str[0].str.upper().eq(sex)
        order = []
        for where in (age & ~young, ~age & lib.batch.ne(a)):
            for genotype in (first,~first):
                order.append(lib.index[same & where & genotype].item())
        assert [d.held_early,d.held_adult]==order[::2]
        assert len(set([*order,d.calibration_early,d.calibration_adult,*lib.index[chosen]]))==10
        yield e,a,sex,lib.index[chosen].to_numpy(),order


def archives(lib):
    bridge = result("cohorts","deep_EM_evoC.tsv")
    assert bridge.tag.nunique()==len(bridge)==24
    assert (bridge.groupby("sample").size()==3).all()
    em_name = bridge[["sample","em_sample"]].drop_duplicates().set_index("sample").em_sample
    assert em_name.index.is_unique and em_name.nunique()==len(em_name)==8
    meta = path("investigations/evoc_strands/extract/spec.json")
    spec = json.loads(meta.read_text())
    coords = path("investigations/evoc_strands/extract/sites.tsv.gz")
    assert sha(coords)==spec["panel"]
    keys = pd.read_table(coords)
    panel = pd.read_parquet(path("investigations/direction/results/em_panel.parquet"),use_threads=False)
    n = len(panel)
    assert n==211420 and panel.chrom.equals(keys.chrom) and np.array_equal(panel.pos0+1, keys.base)
    assert (panel.start==panel.pos0//500*500).all() and not keys.duplicated().any()
    ev = path("investigations/evoc_strands/input/evoc_strands.zip")
    em = path("investigations/em_strands/input/cg_strands.zip")
    assert sha(ev)=="b113e161a59f2407d977e097e885c60fc74efca8ce2b2aa3b5656a2a1fcc949d"
    assert sha(em)=="ff7dab93e5788a15db3e032931d67f32f4343d01cadeebb7abebc2cf02ec7c7a"
    check = {key:digest for group in spec["datasets"] for key,digest in zip(group["samples"],group["expected"],strict=True)}
    evo_data, em_data = {}, {}
    with ZipFile(ev) as f, ZipFile(em) as g:
        a,b = [json.loads(z.read("manifest.json")) for z in (f,g)]
        assert a["panel"]==b["panel_sha256"]==spec["panel"]
        assert a["layout"]=="site, strand (+ then -), field, C order"
        assert a["fields"]==["num_mc","num_hmc","num_modc","num_c","num_total"]
        assert b["format"]=="mm10_forward_C_1based_F_then_R_uint32_n_uint16_freqC_x100_le"
        for s in lib.itertuples():
            y = np.frombuffer(f.read(s.sample_id+".bin"),"<u2").reshape(n,2,5).astype(np.int32)
            assert hashlib.sha256(y.sum(1,dtype="<u4").tobytes()).hexdigest()==check[s.sample_id]
            depth = y[:,:,2]+y[:,:,3]
            assert np.all(y[:,:,0]+y[:,:,1]<=y[:,:,2]) and np.all(depth<=y[:,:,4])
            assert depth.sum(1).min()>0
            div = np.where(depth>0,depth,np.nan)
            evo_data[s.offset]=100*y[:,:,[2,0,1]]/div[:,:,None]
            if s.stage=="adult":
                tag=em_name[s.sample_id]
                assert tag==("ctrl" if s.condition=="control" else "mut")+"_"+s.sex[0].upper()+str(s.batch)
                raw = np.frombuffer(g.read(tag+".bin"),dtype=[("n","<u4"),("f","<u2")]).reshape(n,2)
                count = raw["n"].astype(np.int64)
                assert count.max()<10000
                # The returned hundredths of one percent identify unique integer counts at these depths.
                numerator = np.rint(count*raw["f"]/10000)
                assert (numerator<=count).all() and (2*np.abs(numerator*10000-count*raw["f"])<=count).all()
                em_data[s.offset]=100*numerator/np.where(count>0,count,np.nan)
    assert len(evo_data)==16 and len(em_data)==8
    print("Both count archives, 211,420 ordered CpGs, 16 evoC sum checks and eight common adult pools passed.")
    return panel,evo_data,em_data


def scores(panel):
    f=path("verification/score_differences.tsv.gz")
    assert sha(f)=="26747a9eb220d0ea5a80114662b6f43e0b730a55ee4ef5fa4ca976c0bd74f0e9"
    table=pd.read_table(f).set_index("word")
    words=["".join(z[:3])+"CG"+"".join(z[3:]) for z in product("ACGT",repeat=6)]
    assert list(table.index)==words and list(table)==["A","B","TM","D1"]
    rev=[x.translate(str.maketrans("ACGT","TGCA"))[::-1] for x in words]
    a=table.to_numpy()
    near(a,-table.loc[rev].to_numpy(),1e-12)
    for k in ["code","shift"]:
        assert panel[k].between(0,len(a)-1).all()
    return np.column_stack([a[panel.code],a[panel["shift"]][:,[0,2]]])


def evaluate(x, both, chrom, weight):
    """Regress each strand difference on the part of the DNMT3A score left after the other terms.

    Repeat with each chromosome omitted, renormalizing the fixed weights.
    The same linear contrast on all chemical forms preserves additivity.
    """
    assert len(x)==len(both)==len(chrom)==len(weight)
    assert both.ndim==3 and both.shape[1]==2 and np.isfinite(both).all()
    y=both[:,0]-both[:,1]
    center=both.mean(axis=1)
    z=np.column_stack([np.ones(len(x)),x[:,1:]])
    result=[]
    for c in range(20):
        w=weight*(chrom!=c)
        w=w/w.sum()
        u=w[:,None]*z
        pred=z@np.linalg.solve(u.T@z,u.T@x[:,0])
        residual=w*(x[:,0]-pred)
        assert residual@x[:,0]>0
        slope=residual@y/(residual@x[:,0])
        result.append(np.r_[w@center,slope])
    return np.array(result)


def source_slope(x, pct, chrom, pick):
    ids=np.flatnonzero(pick & np.isfinite(pct).all((1,2)))
    # No regression weights and no need for omitted fits here.
    y=pct[ids,0]-pct[ids,1]
    z=np.column_stack([np.ones(len(ids)),x[ids]])
    beta,_,rank,_=np.linalg.lstsq(z,y,rcond=None)
    assert rank==7
    return beta[1]


def window_terms(dna,order,rows,weight):
    values=[]
    chrom=dna.chrom.iloc[rows].str[3:].to_numpy(int)
    for kind in ["total","mc","hmc"]:
        v=dna[[kind+str(i) for i in order]].to_numpy(float)[rows]
        a,b,c,d=v.T
        values.extend([a,b,c,d,b-a,d-c,(d-c)-(b-a)])
    g=np.column_stack(values)
    assert np.isfinite(g).all()
    return np.stack([np.average(g,axis=0,weights=weight*(chrom!=k)) for k in range(20)])


def verify():
    print("Using",sys.version.split()[0],"pandas",pd.__version__,"NumPy",np.__version__,"Arrow",pa.__version__,"SciPy",scipy.__version__)
    lib=result("acquisition","libraries.tsv").set_index("offset",drop=False)
    assert np.array_equal(lib.index,np.arange(16))
    panel,ev,em=archives(lib)
    x=scores(panel)
    chrom=panel.chrom.str[3:].to_numpy(int)
    dna_file=path("verification/window_dna.parquet")
    assert sha(dna_file)=="349658faa274e0d781b27936c536ebcf8398cf26f32388c43e7ca027e00c1ff2"
    dna=pd.read_parquet(dna_file,use_threads=False)
    region=pd.read_parquet(path("investigations/acquisition/results/windows.parquet"),use_threads=False)
    assert len(region)==len(dna)==131550
    pd.testing.assert_frame_equal(dna[["chrom","start","n"]],region[["chrom","start","n"]])
    location = pd.MultiIndex.from_frame(region[["chrom","start"]]).get_indexer(
        pd.MultiIndex.from_frame(panel[["chrom","start"]]))
    assert (location[panel["tail"]]>=0).all()
    kr=(region.k4_pool>=10)&(region.ring_pool>=10)&(region.k4_d>.5)&(region.ring_d>.5)
    ac=(region.ac_pool>=10)&(region.ac_d<-.5)
    assert (kr==region.flag_both).all() and (ac==region.flag_ac_loss).all()
    w=pd.read_parquet(path("investigations/regulatory_dna/results/gain_quadratic_main_weights.parquet"),use_threads=False)
    primary=result("regulatory_dna","gain_quadratic_main_effects.tsv.gz")
    common=pd.read_table(path("reviews/audit_primary/transfer.tsv"))
    em_fits=result("em_strands","effects.tsv.gz")
    ev_fits=result("evoc_strands","estimates.tsv.gz")
    strong=result("evoc_strands","rates.tsv.gz")
    measured=np.logical_and.reduce([np.isfinite(d).all((1,2)) for d in ev.values()])
    eligible=measured & np.logical_and.reduce([np.isfinite(d).all(1) for d in em.values()])
    subjects=["T","M","H","EM"]
    both_keys=[k+"_d_"+v for v in ("mean","slope") for k in subjects]
    all_keys=[k+"_"+j for k in ["total","mc","hmc"] for j in
              ["P12_ctrl","P12_mut","adult_ctrl","adult_mut","P12","adult","interaction"]]
    fit,observed,covered={},{},{}
    separate,gaps,assay=[],[],[]
    for e,a,sex,sel,order in assignment_order(lib):
        key=e,a,sex
        p,q,c,d=order
        sl=dna[["total"+str(i) for i in sel]].to_numpy(float)
        gain=sl[:,2:].mean(1)-sl[:,:2].mean(1)>=20
        assert np.array_equal(gain,region["gain"+str(e)+str(a)])
        selected=(location>=0)&gain[location]&panel["tail"].to_numpy()
        assert np.array_equal(selected,(panel["tail"]&panel[f"gain{e}{a}"]).to_numpy())
        if key==(1,1,"F"):
            print("First screen:",int(gain.sum()),"normal gains with",int((gain&kr&~ac).sum()),
                  "joint K4/RING1B only,",int((gain&ac&~kr).sum()),"Ac loss only,",int((gain&ac&kr).sum()),"both.")
        separate.append(np.stack([source_slope(x,ev[i],chrom,selected) for i in order]))
        assay.append([source_slope(x,em[i][:,:,None],chrom,selected)[0] for i in [c,d]])
        keep=selected&measured&(abs(x[:,0])>=2)
        gaps.append([np.average(np.sign(x[keep,0])*(ev[i][keep,0,0]-ev[i][keep,1,0])) for i in order])
        joined=np.concatenate([ev[d]-ev[c],(em[d]-em[c])[:,:,None]],axis=2)
        for mode,model in [("core","calibrated"),("common","full")]:
            sw=w[(w["mode"]==mode)&(w.model==model)&(w.test_sex==sex)&(w.early==e)&(w.adult==a)]
            assert sw.site.is_unique and (sw.weight>0).all()
            for arm,case in [("KR",True),("Ac",False)]:
                pset=sw[sw.case==case]
                index=pset.site.to_numpy()
                ww=pset.weight.to_numpy()
                assert gain[index].all() and (kr.iloc[index]==case).all() and (ac.iloc[index]!=case).all()
                near(ww.sum(),1)
                observed[mode,arm,key]=window_terms(dna,order,index,ww)
                masses=np.zeros(len(region))
                masses[index]=ww
                idx=np.flatnonzero(selected&eligible&(masses[location]>0))
                at=location[idx]
                sites,inv,n=np.unique(at,return_counts=True,return_inverse=True)
                weights=masses[at]/n[inv]
                near(weights.sum(),masses[sites].sum())
                covered[mode,arm,key]=(len(idx),len(sites),weights.sum())
                fit[mode,arm,key]=evaluate(x[idx],joined[idx],chrom[idx],weights)
    # All genotype signs are mutant minus control. The control-vs-age
    # quantities use separate pools from those used to define the gain group.
    def changes(arr):
        y=np.mean(arr,axis=0)
        return dict(P12_ctrl=y[0],P12_mut=y[1],adult_ctrl=y[2],adult_mut=y[3],
                    P12=y[1]-y[0],adult=y[3]-y[2],interaction=y[3]-y[2]-y[1]+y[0])
    for label,arr in changes(separate).items():
        for field,value in zip(["T","M","H"],arr):
            query=ev_fits.query("group=='gain' and rule=='each1' and term=='A' and contrast==@label and field==@field")
            near(query.value.item(),value)
    for label,val in changes(gaps).items():
        q=strong.query("group=='gain' and rule=='all1' and method=='strong' and side=='gap' and chemical=='T' and effect==@label")
        near(q.value.item(),val)
    em_slope=np.diff(np.mean(assay,axis=0)).item()
    near(em_fits.query("group=='gain' and coverage=='each1' and term=='A' and response=='strand_T' and effect=='mut_minus_ctrl'").value.item(),em_slope)
    print("Normal gains, adult strand slope changes: evoC (total, 5mCG, 5hmCG)",np.round(changes(separate)["adult"],4),"EM",round(em_slope,4))
    print("Strong sequence preference, adult gaps:",np.round(np.mean(gaps,axis=0)[2:],4))
    n_checked=0
    for mode,model in [("core","calibrated"),("common","full")]:
        for arm,role in zip(ARMS,["case","other","difference"]):
            def select(table):
                g=[np.array([table[mode,a,(p,q,s)] for p,q,s in product([1,2],[1,2],"FM")]) for a in ARMS[:2]]
                return g[0]-g[1] if arm==ARMS[2] else g[ARMS.index(arm)]
            window=select(observed).mean(axis=0)
            same=select(fit)
            for k,tag in enumerate(all_keys):
                tab_check(primary[(primary["mode"]==mode)&(primary.model==model)&(primary.arm==role)&
                                  (primary.endpoint==tag)],window[:,k])
                n_checked+=1
            for k,tag in enumerate(both_keys):
                q=common[(common["mode"]==mode)&(common.arm==arm)&(common.label=="all")&(common["item"]==tag)]
                tab_check(q,same[:,:,k].mean(axis=0))
                measured_pairs=same[:,0,k].reshape(2,2,2).mean(axis=0)
                near(measured_pairs.ravel(),q[["F2","M2","F1","M1"]].to_numpy()[0])
                n_checked+=1
            if arm in ARMS[:2]:
                sizes=select(covered)
                print(mode,arm,"common sites",int(sizes[:,0].min()),"to",int(sizes[:,0].max()),"retained weight",
                      np.round([sizes[:,2].min(),sizes[:,2].max()],4))
            print(mode,arm,"adult total",round(window[0,5],4),"same-site adult changes in amount and slope",
                  np.round(same[:,0,[0,3,4,7]].mean(axis=0),4))
    assert n_checked==174
    print("PASS",n_checked,"estimates and genomic intervals, all adult pool values for the transferred effects, and the main strand results.")
    return sorted(CHECKED)


if __name__=="__main__":
    paths=verify()
    print("Files used:",len(paths))
    if sys.argv[1:]==["--files"]:
        for f in paths:
            print("INPUT",sha(f),f.relative_to(ROOT))
    elif len(sys.argv)>1:
        raise SystemExit("The only option is --files")
