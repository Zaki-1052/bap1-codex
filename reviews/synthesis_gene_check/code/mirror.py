# reviews/synthesis_gene_check/code/mirror.py
"""Select one full gain peak and mirrored comparison CpGs on different coding genes."""
import numpy as np
import pandas as pd
from inputs import (W, R, RNA, AUTO, OUT, D, read, register, save, report_inputs,
                    dna_libraries, intervals)
from site_tests import collect, decode

def closest(ordered, query):
    """Sorted coordinates, with the smaller coordinate winning a tie."""
    right = np.minimum(np.searchsorted(ordered,query),len(ordered)-1)
    left = np.maximum(right-1,0)
    return np.where(abs(ordered[left]-query)<=abs(ordered[right]-query),left,right)

def candidate_regions(chrom, z, genes, peaks, eligible):
    pos = z.pos.values.astype("i8")
    assert (np.diff(pos)>0).all()
    gene = z.gene.to_numpy()
    assert set(gene)<=set(genes.index)
    assert np.all(genes.loc[gene,"start"].values <= pos)
    assert np.all(genes.loc[gene,"end"].values > pos)
    who = (~z.Up&z.dist.gt(2000)).to_numpy()
    references=np.flatnonzero(who)
    ref_pos=pos[references]
    gain_count=np.zeros(len(pos),int)
    for p in peaks.itertuples():
        i,j=pos.searchsorted([p.start,p.end])
        gain_count[i:j]+=1
    assert np.array_equal(z.Up,gain_count>0)
    retained=[]
    nanchor=0
    for p in peaks.itertuples():
        i,j=pos.searchsorted([p.start,p.end])
        if j-i<10:
            continue
        for g in np.unique(gene[i:j]):
            if g not in eligible:
                continue
            a = np.flatnonzero(gene[i:j]==g)+i
            if len(a)<10:
                continue
            nanchor+=1
            center = pos[a].mean()
            floor = max(5000,abs(pos[a]-center).max()+1000)
            left,right=pos.searchsorted([genes.at[g,"start"],genes.at[g,"end"]])
            dist=abs(pos[left:right]-center)
            src=np.flatnonzero(who[left:right]&(dist>=floor)&(dist<=500000))+left
            if len(src)<10:
                continue
            assert np.all(gene[src]==g)
            dest=references[closest(ref_pos,2*center-pos[src])]
            return_src=references[closest(ref_pos,2*center-pos[dest])]
            error=abs(pos[src]+pos[dest]-2*center)
            other_dist=abs(pos[dest]-center)
            accept=((return_src==src)&(error<=100)&(gene[dest]!=g)&(other_dist>=floor)&(other_dist<=500000))
            for h in np.unique(gene[dest[accept]]):
                used = accept & (gene[dest]==h)
                n=int(used.sum())
                if n<10:
                    continue
                sa=src[used]
                sb=dest[used]
                assert np.unique(sa).size==np.unique(sb).size==n
                assert np.all((pos[sa]-center)*(pos[sb]-center)<0)
                retained.append(dict(chrom=chrom,peak=p.row_id,start=p.start,end=p.end,
                                     focal=g,other=h,center=center,anchor=a,same=sa,neighbor=sb,
                                     score=2*n*len(a)/(n+len(a)),n_pairs=n,n_anchor=len(a)))
    return nanchor,retained

def select(entries):
    chosen=[]
    used=set()
    peaks=set()
    for item in sorted(entries,key=lambda e:(-e["score"],e["start"],e["focal"],e["other"])):
        if item["focal"] in used or item["other"] in used or item["peak"] in peaks:
            continue
        chosen.append(item)
        used.update([item["focal"],item["other"]])
        peaks.add(item["peak"])
    return chosen

def metadata(genes):
    assay = read(RNA)
    r = assay.set_index("gene_id")
    obs = read(RNA.parent/"public_rnaseq_biology.tsv")
    ids = obs.query("stage=='adult' and condition=='ctrl'").accession.to_list()
    assert len(ids)==7
    tpm = read(RNA.parent/"salmon_all_gene_tpm.tsv").set_index("gene_id")[ids]
    assert np.isfinite(tpm.to_numpy()).all() and np.min(tpm.to_numpy())>=0
    genes = genes.copy()
    genes["log2tpm"]=np.log2(1+tpm.mean(axis=1).reindex(genes.gene_id).values)
    genes["rna"]=r.log2FoldChange.where(r.in_model).reindex(genes.gene_id).values
    return genes

def raw_gene_means(z,ref,chrom):
    # Ensure the existing site table yields the independently reconstructed all-site amounts.
    for tag,up in zip(["inside","rest"],[True,False],strict=True):
        data=ref[(ref.chrom==chrom)&(ref.arm==tag)].set_index("gene").sort_index()
        p=z[z.Up==up]
        fields=[key+str(i) for key in ["M","H","T"] for i in range(8,16)]
        z1=p[fields].astype("f8").groupby(p.gene).mean().loc[data.index]
        z2=np.column_stack(decode(data))
        np.testing.assert_allclose(z1.values,z2,atol=5e-6,rtol=1e-7)

def extract(chrom,z,entries,g):
    pos=z.pos.to_numpy()
    values = {k:z[[k+str(i) for i in range(16)]].to_numpy(float) for k in "MHT"}
    out=[]
    paired=[]
    anchors=[]
    for s in entries:
        info={k:v for k,v in s.items() if k not in ["anchor","same","neighbor"]}
        keys=["anchor","same","neighbor"]
        a,x,y=[s[k] for k in keys]
        used=np.r_[a,x,y]
        assert len(np.unique(used))==len(used)
        assert z.Up.values[a].all() and not z.Up.values[np.r_[x,y]].any()
        assert z.iloc[np.r_[x,y]].dist.min()>2000
        err=abs(abs(pos[x]-s["center"])-abs(pos[y]-s["center"]))
        info["max_error"]=np.max(err)
        info["mean_error"]=np.mean(err)
        info["mean_radius"]=np.mean(abs(pos[np.r_[x,y]]-s["center"]))
        paired.append(pd.DataFrame(dict(chrom=chrom,peak=s["peak"],same=pos[x],neighbor=pos[y])))
        anchors.append(pd.DataFrame(dict(chrom=chrom,peak=s["peak"],anchor=pos[a])))
        for gene,name in [(s["focal"],"focal"),(s["other"],"other")]:
            rec=g.loc[gene]
            assert rec.chrom==chrom
            for item in ["gene_id","name","start","end","strand","log2tpm","rna"]:
                info[name+"_"+item]=rec[item]
        for tag,subset in zip(keys,[a,x,y],strict=True):
            info[tag+"_tss_bp"]=z.dist.values[subset].mean()
            info[tag+"_atac"]=z.active.values[subset].mean()
            for k in "MHT":
                for j,val in enumerate(values[k][subset].mean(0)):
                    info[tag+"_"+k+str(j)] = val
        out.append(info)
    return out,paired,anchors

def main():
    _,_=dna_libraries()
    genes,peaks = intervals()
    peaks=peaks[peaks.use&peaks.Annotation.eq("K119ub_Up")]
    genes=metadata(genes[genes.use&genes.iso].set_index("row_id"))
    d=pd.read_parquet(register(OUT/"direct_regions.parquet"))
    ref=d.loc[d.test=="all"]
    eligible=set(ref.gene)
    assert len(eligible)==2351
    summary=[]; results=[]; cmp=[]; anc=[]
    for chrom in AUTO:
        z=pd.read_parquet(register(W/"retained/discordance/genic"/f"{chrom}.parquet"))
        raw_gene_means(z,ref,chrom)
        n,entries=candidate_regions(chrom,z,genes[genes.chrom==chrom],peaks[peaks.chrom==chrom],eligible)
        pick=select(entries)
        xx,cc,aa=extract(chrom,z,pick,genes)
        results.extend(xx); cmp.extend(cc); anc.extend(aa)
        report=dict(chrom=chrom,possible_anchors=n,candidates=len(entries),selected=len(pick),
                    site_pairs=sum(e["n_pairs"] for e in pick))
        summary.append(report)
        print(report,flush=True)
    t=pd.DataFrame(results).sort_values(["chrom","start"])
    assert t.peak.is_unique and t.focal.is_unique and t.other.is_unique and not set(t.focal)&set(t.other)
    assert t.max_error.max()<=100+1e-7
    t.to_parquet(OUT/"mirror_regions.parquet",index=False,compression="zstd")
    all_sites=pd.concat(cmp)
    all_anchors=pd.concat(anc)
    pos=pd.concat([a[["chrom",q]].rename(columns={q:"p"}) for a,q in [(all_anchors,"anchor"),(all_sites,"same"),(all_sites,"neighbor")]])
    assert not pos.duplicated().any()
    save(all_sites,"mirror_pairs.tsv.gz")
    save(all_anchors,"mirror_anchors.tsv.gz")
    save(pd.DataFrame(summary),"mirror_support.tsv")
    report_inputs("mirror")
    print(t[["n_anchor","n_pairs","mean_radius","mean_error","max_error","focal_log2tpm","other_log2tpm"]].describe())

if __name__=="__main__":main()
