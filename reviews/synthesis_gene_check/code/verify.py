# reviews/synthesis_gene_check/code/verify.py
"""Portable read-only verification of the main observables independent of analysis code."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,t as student
import hashlib

ROOT=Path(__file__).resolve().parents[1]
R=ROOT.parents[1]
DATA=ROOT/"results"
def table(name):
    return pd.read_csv(DATA/name,sep="\t")
def verify_hash():
    checked=set()
    for path in DATA.glob("*_inputs.tsv"):
        d=table(path.name)
        for item in d[d.root=="research"].itertuples():
            file=R/item.path
            if file in checked:
                continue
            with open(file,"rb") as f:
                assert item.sha256==hashlib.file_digest(f,"sha256").hexdigest(),item.path
            checked.add(file)
    return len(checked)

def readout(data,name,offset):
    M=np.stack([data[name+"M"+str(k+offset)] for k in range(8)])
    H=np.stack([data[name+"H"+str(k+offset)] for k in range(8)])
    S=M+H
    F=np.divide(100*H,S,where=S>0,out=np.full_like(S,np.nan))
    q=S[4:]-S[:4]
    delta_f=F[4:]-F[:4]
    amount=q*(F[4:]+F[:4])/200
    composition=delta_f*(S[4:]+S[:4])/200
    d=H[4:]-H[:4]
    assert np.nanmax(abs(d-amount-composition))<1e-11
    return d,delta_f,amount,composition

def main():
    print("verified accessible research inputs",verify_hash())
    coverage=table("count_check.tsv")
    assert coverage.genes.sum()==20593 and coverage.peaks.sum()==40852
    assert coverage.common_CpGs.sum()==18698728
    assert table("site_checks.tsv").max_abs.max()<1e-5
    d=pd.read_parquet(DATA/"direct_regions.parquet").query("test=='all'")
    a,b=[d.query("arm==@k").set_index("gene").sort_index() for k in ["inside","rest"]]
    assert a.index.equals(b.index) and len(a)==2351
    i,si,am,co=readout(a,"",0)
    o,so,am2,co2=readout(b,"",0)
    p,_,_,_=readout(a,"P",0)
    q,_,_,_=readout(b,"P",0)
    ages=table("development.tsv")
    vals=ages[(ages.test=="all")&(ages.metric=="H")&(ages["where"]=="difference")].set_index("stage")
    np.testing.assert_allclose([(i-o).mean(),(p-q).mean(),(i-o).mean()-(p-q).mean()],
                              vals.loc[["adult","P12","interaction"],"mean"],atol=1e-9)
    assert ((i.mean(0)>0)&(o.mean(0)<0)).sum()==819
    assert ((i.mean(0)<0)&(o.mean(0)>0)).sum()==149
    assert ((i[::2].mean(0)>0)&(o[::2].mean(0)<0)&(i[1::2].mean(0)>0)&(o[1::2].mean(0)<0)).sum()==502
    defined=np.isfinite(si+so).all(0)
    assert defined.sum()==2237
    assert ((i.mean(0)>0)&(o.mean(0)<0)&(si.mean(0)<0)&(so.mean(0)<0)).sum()==505
    g=table("geography.tsv")
    for name,amount,comp in [("inside",am,co),("rest",am2,co2)]:
        u=g[(g.test=="all")&(g.arm==name)&(g.subset=="defined")].set_index("metric")
        np.testing.assert_allclose([amount[:,defined].mean(),comp[:,defined].mean()],
                      u.loc[["H_amount","H_composition"],"mean"],atol=1e-10)
    print("age, chemistry and sign counts confirmed")
    t=pd.read_parquet(DATA/"direct_mirror.parquet")
    paths=[table("mirror_anchors.tsv.gz"),table("mirror_pairs.tsv.gz")]
    assert t.peak.is_unique and t.focal.is_unique and t.other.is_unique and not set(t.focal)&set(t.other)
    anchors=paths[0].groupby("peak").anchor.mean()
    peers=paths[1].merge(t,on=["chrom","peak"],validate="many_to_one")
    assert np.max(abs(peers.same+peers.neighbor-2*peers.peak.map(anchors)))<=100.000001
    for label,role in [("same","focal"),("neighbor","other")]:
        assert (peers[label]>=peers[role+"_start"]).all() and (peers[label]<peers[role+"_end"]).all()
    assert (peers.same-peers.center).mul(peers.neighbor-peers.center).lt(0).all()
    ids=table("mirror_covariates.tsv").set_index("peak").loc[t.peak]
    x,y,z=[readout(t,role+"_",8)[1] for role in ["anchor","same","neighbor"]]
    valid=np.isfinite(x+y+z).all(0)
    assert np.array_equal(valid,ids.all_defined)
    observed=table("mirror_test.tsv")
    for label,mask in [("valid",valid), ("n25",valid&ids.n25.values),
                       ("both_measured",valid&ids.both_measured.values), ("close_expression",valid&ids.close_RNA.values)]:
        for j,fold in enumerate(["B1_B2","B2_B1"]):
            focal=x[j::2,mask].mean(0)
            result=[spearmanr(focal,arr[1-j::2,mask].mean(0)).statistic for arr in [y,z]]
            rec=observed[(observed.metric=="F")&(observed.model==label)&(observed.split==fold)].iloc[0]
            assert rec.n==mask.sum()
            np.testing.assert_allclose(result,[rec.same,rec.neighbor],atol=1e-10)
            assert abs(result[0]-result[1]-rec.gap)<1.e-10
            print("verified",label,fold,rec.n,"triplets",result)
    # Check the plotted points and forest intervals using nuisance projection through a QR factorization.
    fig=table("figure_points.tsv").set_index("peak").loc[t.peak[valid]]
    for key,array in [("anchor",x),("same",y),("neighbor",z)]:
        np.testing.assert_allclose(fig[[key+"1",key+"2"]],np.c_[array[::2,valid].mean(0),
                                 array[1::2,valid].mean(0)],rtol=1e-10,atol=1e-9)
    design=["tpm_focal","tpm_other","size_focal","size_other","n_anchor","n_pairs","mean_radius"]+[
        tag+"_"+cov for tag in ["anchor","same","neighbor"] for cov in ["P12_T","P12_H","tss_bp","atac"]]
    for model,mask,cov in [
            ("valid",valid,[]),
            ("all_controls_partial",valid&ids.RNA_ok.values,design),
            ("close_expression",valid&ids.close_RNA.values,[]),
            ("RNA_change_partial",valid&ids.both_lfc.values&ids.RNA_ok.values,design+["lfc_focal","lfc_other"])]:
        for j,split in enumerate(["B1_B2","B2_B1"]):
            keep=t.chrom.values[mask]
            inputs=np.column_stack([x[j::2,mask].mean(0),y[1-j::2,mask].mean(0),z[1-j::2,mask].mean(0),
                                    ids[cov].values[mask]])
            def projected(use):
                data=pd.DataFrame(inputs[use]).rank().to_numpy()
                nuisance=np.column_stack([np.ones(len(data)),data[:,3:]])
                assert np.linalg.matrix_rank(nuisance)==nuisance.shape[1]
                q,_=np.linalg.qr(nuisance,mode="reduced")
                e=data[:,:3]-q@(q.T@data[:,:3])
                e=e/np.linalg.norm(e,axis=0)
                score=e[:,0]@e[:,1:]
                return score[0]-score[1]
            direct=projected(np.ones(len(keep),bool))
            omits=np.array([projected(keep!=c) for c in pd.unique(keep)])
            assert len(omits)==19
            hw=student.ppf(.975,18)*np.sqrt(np.sum((omits-omits.mean())**2)*18/19)
            row=observed[(observed.split==split)&(observed.metric=="F")&(observed.model==model)].iloc[0]
            np.testing.assert_allclose([direct,direct-hw,direct+hw],[row.gap,row.genome_lo,row.genome_hi],
                                        atol=1e-9,rtol=1e-9)
    print("all plotted points and 8 chromosome intervals verified")
    print("all portable checks passed")

if __name__=="__main__": main()
