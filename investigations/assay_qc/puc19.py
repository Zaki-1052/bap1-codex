# investigations/assay_qc/puc19.py
"""Verify each evoC pUC19 CG call by BAM tag parsing and audit the archived regression."""
from collections import Counter
from scipy.stats import linregress
import pysam
from common import *
from clip_identity import junctions, HERE, LEFT, RIGHT, digest

REF=M/"biomodal/emseq/EM-seq/assets/methylation_controls.fa"
SEQ=REF.read_text().split(">plasmid_puc19c")[-1].replace("\n","").strip().upper()
HIST=M/"biomodal/non_cg_analysis/comparison"
CG={"m":"mc","h":"hmc","C":"uncertain"}
METH=["mc","hmc","modc"]
INPUT={}

def register(f):
    INPUT[str(f.relative_to(P))]=hash_file(f)
    return f

def in_cg(r,reverse):
    start=r-int(reverse)
    return SEQ[start:start+2]=="CG"

def read_vendor(root,sid):
    data=[]
    for field in METH:
        file=register(one(root/"controls/modc_quantification",sid+".*CG."+field+"_bismark.bed.gz"))
        d=read(file,header=None)
        d=d.loc[d[0]=="pUC19"].copy()
        assert d[1].is_unique and (d[1]+1==d[2]).all()
        assert all(in_cg(r,False) or in_cg(r,True) for r in d[1])
        d=d.set_index(1)
        data.append(d[4].rename(field))
        if field=='mc':
            total=(d[4]+d[5]).rename("denominator")
        else:
            assert np.array_equal(total,d[4]+d[5])
    m=pd.concat([total,*data],axis=1)
    m["uncertain"]=m.modc-m.mc-m.hmc
    assert m.uncertain.min()>=0
    m.index.name="puc19_pos0"
    return m

def reparse(root,sid,expected):
    p=register(one(root/"controls/bams",sid+".*.bam"))
    small=[]
    rows=[]
    query=Counter()
    # Iterate from beginning to end. BAM indexes are unused.
    with pysam.AlignmentFile(str(p),"rb") as src:
        assert src.get_reference_length("pUC19")==len(SEQ)
        for a in src:
            if a.reference_name!="pUC19":
                continue
            assert a.flag in (0,16)
            fragments=junctions(a)
            positions=dict(a.get_aligned_pairs(matches_only=True))
            called={}
            for k,v in a.modified_bases.items():
                assert k[2] in CG and k[1]==int(a.is_reverse)
                for q,_ in v:
                    assert q not in called
                    called[q]=CG[k[2]]
            reads=Counter()
            for q,r in positions.items():
                if not in_cg(r,a.is_reverse) or a.query_sequence[q]!=("G" if a.is_reverse else "C"):
                    continue
                state=called.get(q,"unmodified")
                reads[state]+=1
                query[(r,state)]+=1
            rows.append(dict(sample_id=sid,start=a.reference_start,end=a.reference_end,cigar=a.cigarstring,
                        strand="-" if a.is_reverse else "+",left_clip=a.query_alignment_start,
                        right_clip=a.query_length-a.query_alignment_end,junction=bool(fragments),
                        denominator=sum(reads.values()),mc=reads["mc"],hmc=reads["hmc"],
                        uncertain=reads["uncertain"],modc=sum(reads[k] for k in CG.values())))
            for side,frag in fragments.items():
                small.append([sid,side,len(frag),digest(frag[-10:] if side=="left" else frag[:10])])
    reads=pd.DataFrame(rows)
    assert set(r for (r,_) in query) <= set(expected.index)
    for r,row in expected.iterrows():
        for state in CG.values():
            assert query[r,state]==row[state],(sid,r,state,query[r,state],row[state])
        assert sum(query[r,s] for s in [*CG.values(),"unmodified"])==row.denominator
    print(root.name,sid,"all strand-site counts matched",len(expected),len(rows),flush=True)
    return reads,small

def summarize(meta,site,reads):
    masks={"all_sites":np.ones(len(site),bool),"mask_72bp":~site.puc19_pos0.between(LEFT,RIGHT-1),
           "mask_112bp":~site.puc19_pos0.between(LEFT-20,RIGHT+19)}
    rows=[]
    for label,keep in masks.items():
        t=site[keep]
        rows.append(dict(filter=label,**t[["denominator",*METH]].sum().to_dict()))
    for label,keep in [("exclude_junctions",~reads.junction),("only_junctions",reads.junction),
                       ("no_clip_ge10",(reads.left_clip<10)&(reads.right_clip<10)),
                       ("exclude_near_breaks",~(((reads.left_clip>=5)&reads.start.between(LEFT-2,LEFT+2))|
                                                ((reads.right_clip>=5)&reads.end.between(RIGHT-2,RIGHT+2))))]:
        t=reads[keep]
        rows.append(dict(filter=label,n_reads=len(t),**t[["denominator",*METH]].sum().to_dict()))
    out=pd.DataFrame(rows)
    for k in METH:
        out[k+"_pct"]=100*out[k]/out.denominator.where(out.denominator>0)
        assert abs(out[k+"_pct"].iloc[0] - 100*(1-meta["dqs_puc19_"+k+"_specificity"]))<0.0002
    out["sample_id"]=meta.sample_id
    out["condition"]=meta.condition
    out["batch"]=meta.batch if "batch" in meta else "earlier"
    out["sex"]=meta.sex
    for k in ["chg","chh"]:
        out[k+"_pct"]=meta["modality_summary_"+k+"_autosomes_modc"]
    return out

def regress(merged,meta):
    records=[]
    for label,g in merged.groupby("filter"):
        if label=="only_junctions":
            continue
        for context in ["chh","chg"]:
            y=g[context+"_pct"].to_numpy()
            x=g.modc_pct.to_numpy()
            gt=(g.condition=="mutant").to_numpy()
            if label=="all_sites":
                old=meta.loc[g.sample_id,"dqs_puc19_modc_specificity"].to_numpy()
                x=(1-old)*100  # use the original rounded metric, as in atlas_comparison.py
            for drop in ["none",*g.sample_id]:
                use=(g.sample_id!=drop).to_numpy()
                reg=linregress(x[use],y[use])
                dx=x[gt&use].mean()-x[~gt&use].mean()
                dy=y[gt&use].mean()-y[~gt&use].mean()
                records.append(dict(filter=label,context=context,omitted=drop,n=use.sum(),r=reg.rvalue,
                                    r2=reg.rvalue**2,slope=reg.slope,intercept=reg.intercept,
                                    delta_puc19_pp=dx,delta_apparent_ch_pp=dy,implied_delta_pp=reg.slope*dx))
    return pd.DataFrame(records)

def main():
    register(REF)
    for hist in ("atlas_comparison.py","comparison.txt","conversion_confound.png"):
        register(HIST/hist)
    allreads=[];sites=[];counts=[];clips=[]
    for label,root in [("current",A),("earlier_1",A.parent/"run-1"),("earlier_2",A.parent/"run-2")]:
        summary=pd.read_csv(register(one(root/"reports","*Summary.csv")))
        if label=="current":
            meta=summary.set_index("sample_id")
        for _,sample in summary.iterrows():
            sid=sample.sample_id
            d=read_vendor(root,sid)
            x,parts=reparse(root,sid,d)
            d=d.reset_index()
            d["sample_id"]=sid
            d["condition"]=sample.condition
            x["condition"]=sample.condition
            out=summarize(sample,d,x)
            for obj in [x,d,out]:
                obj["release"]=label
            allreads.append(x);sites.append(d);counts.append(out)
            clips.extend([[label,*t] for t in parts])
    d=pd.concat(counts,ignore_index=True)
    write(d,HERE/"puc19_samples.tsv")
    write(pd.concat(allreads),HERE/"puc19_reads.tsv.gz")
    write(pd.concat(sites),HERE/"puc19_cg.tsv.gz")
    write(pd.DataFrame(clips,columns=["release","sample_id","side","length","flank10_sha256"]),HERE/"junction_reads.tsv")
    z=regress(d[d.release=="current"],meta)
    write(z,HERE/"regression.tsv")
    print(z[z.omitted=="none"].to_string(index=False))
    print(d[d.release=="current"].groupby(["condition","filter"])[["mc","hmc","modc","denominator"]].sum())
    write(pd.DataFrame(INPUT.items(),columns=["path_under_repos","sha256"]),HERE/"inputs.tsv")

if __name__=="__main__":
    main()
