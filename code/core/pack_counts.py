# research/code/core/pack_counts.py
"""Build per-CpG count matrices and check positions and fractions against each library BigWig."""
from common import *
import gzip
import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
import subprocess
from functools import partial

H="# Chrom Start num_modC num_mC num_hmC num_C num_total strand"
FIELDS=H[2:].split()
AUTO_NAMES=[s[3:] for s in AUTO]
DEST=W/"retained/quant"
TEMP=W/"scratch/quant"

def get_input(folder,sid):
    return one(folder,sid+".genome.modc_quant.tsv.gz")

def parse(sid,folder):
    f=get_input(folder,sid)
    with gzip.open(f,'rt') as h:
        assert h.readline().strip()==H,f
    holder={c:[] for c in AUTO_NAMES}
    for x in pd.read_csv(f,sep="\t",header=None,skiprows=1,names=FIELDS,
             dtype={"Chrom":str,"Start":"i4","num_modC":"i8","num_mC":"i8","num_hmC":"i8","num_C":"i8","num_total":"i8","strand":str},
             chunksize=1000000):
        for c,y in x.groupby("Chrom",sort=False):
            if c not in holder:continue
            assert (y.strand==".").all()
            vals=y[["Start","num_mC","num_hmC","num_modC","num_C","num_total"]].to_numpy()
            assert vals.min()>=0 and vals[:,1:].max()<=2**31-1
            holder[c].append(vals.astype("i4"))
    for c,arrs in holder.items():
        a=np.vstack(arrs)
        pos,mc,hmc,mod,uc,total=a.T
        assert np.all(np.diff(pos)>0) and np.all(mod>=mc+hmc) and np.all(mod+uc<=total)
        np.save(TEMP/f"{sid}_chr{c}.npy",a,allow_pickle=False)
    print(sid,f.stat().st_size,hash_file(f),flush=True)

def verify(chrom,ids):
    grid=np.load(C/f"{chrom}.npz")
    pos=grid["pos"]
    rates=grid["rates"]
    raw=np.zeros((len(pos),len(ids),5),dtype="i4")
    audit=[]
    for j,sid in enumerate(ids):
        v=np.load(TEMP/f"{sid}_{chrom}.npy")
        k=np.searchsorted(pos,v[:,0]-1)
        assert np.array_equal(pos[k],v[:,0]-1)
        raw[k,j]=v[:,1:]
        mc,hmc,mod,uc,total=raw[:,j].T
        i,=np.flatnonzero(grid["sample_id"]==sid)
        rate=rates[:,i].astype(float)/1000
        covered=mod+uc>0
        valid=rate[:,0]>=0
        assert np.array_equal(covered,valid),(chrom,sid,np.sum(covered!=valid))
        expected=raw[covered,j,:2]/(mod+uc)[covered,None]
        difference=np.abs(rate[covered]-expected)
        assert difference.max()<=.000501,(sid,chrom,difference.max(),(difference>.000501).sum())
        audit.append(dict(chrom=chrom,sample_id=sid,reference_cgs=len(pos),n_rows=len(v),n_covered=covered.sum(),
                 n_min10=(mod+uc>=10).sum(),max_rounding=difference.max(),mc=mc.sum(),hmc=hmc.sum(),mod=mod.sum(),
                 unmodified=uc.sum(),unknown=(mod-mc-hmc).sum(),other=(total-mod-uc).sum(),total=total.sum(),
                 max_depth=total.max()))
    return raw,audit

def summarize(audit,ids):
    z=audit.groupby("sample_id").sum(numeric_only=True).loc[ids].copy()
    info=qc_samples().set_index("sample_id").loc[ids]
    for field,name in [("mc","mc"),("hmc","hmc"),("mod","modc"),("unmodified","c"),("unknown",None)]:
        z[field+"_pct"]=100*z[field]/(z["mod"]+z["unmodified"])
        if name:
            z[field+"_vendor"]=info["modality_summary_cg_autosomes_"+name]
            z[field+"_diff"]=z[field+"_pct"]-z[field+"_vendor"]
    z=z.drop(columns=["max_depth","max_rounding"])
    return z.reset_index()

def check_call(sid,folder):
    subprocess.run([sys.executable,__file__,"--sample",sid,"--folder",str(folder)],check=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--stage",choices=["P12","adult"])
    ap.add_argument("--sample")
    ap.add_argument("--folder",required=True,type=Path)
    ap.add_argument("--workers",type=int,default=4)
    ap.add_argument("--resume",action="store_true")
    args=ap.parse_args()
    if args.sample:
        parse(args.sample,args.folder)
        return
    if args.stage is None:ap.error("Specify stage")
    TEMP.mkdir(exist_ok=True,parents=True)
    dest=DEST/args.stage
    dest.mkdir(exist_ok=True,parents=True)
    ids=qc_samples().loc[lambda x:x.stage.eq(args.stage),"sample_id"].to_list()
    assert len(ids)==8
    for sid in ids:
        print(sid,get_input(args.folder,sid),flush=True)
    todo=[s for s in ids if not(args.resume and all((TEMP/f"{s}_{c}.npy").is_file() for c in AUTO))]
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(partial(check_call,folder=args.folder),todo))
    audits=[]
    for chrom in AUTO:
        raw,audit=verify(chrom,ids)
        np.savez_compressed(dest/f"{chrom}.npz",raw=raw,sample_id=np.array(ids),
                            fields=["num_mC","num_hmC","num_modC","num_C","num_total"])
        audits.extend(audit)
        print(chrom,"max rounding",max(i["max_rounding"] for i in audit),flush=True)
    audit=pd.DataFrame(audits)
    write(audit,OUT/f"counts_{args.stage}_by_chr.tsv")
    summary=summarize(audit,ids)
    print(summary.filter(regex="sample_id|pct|diff").to_string(index=False))
    write(summary,OUT/f"counts_{args.stage}_summary.tsv")

if __name__=="__main__":
    main()
