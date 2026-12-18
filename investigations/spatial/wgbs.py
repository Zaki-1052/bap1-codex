# investigations/spatial/wgbs.py
"""Compare shallow WGBS to evoC changes, testing both all read and site-matched estimates."""
from itertools import product
from site_panel import *

REGIONS=["core","inner","flank","outer"]
PAIRS=[(i,j) for i,j in product([0,1],[2,3])]
def counts_at_peaks(x,g):
    return np.bincount(x,weights=g,minlength=int(x.max()+1))

def add_sums(counters,k,values,idx):
    if k not in counters:
        counters[k]=np.zeros((4,4,3,max_id),dtype="f8")
    for i,v in enumerate(values):
        np.add.at(counters[k][i],(idx[0],idx[1],idx[2]),v)

def wgbs_by_locus():
    global max_id
    anchors=load_anchors()
    max_id=len(anchors)
    # Each argument to add_sums is a set of four measurements, one entry for each CpG occurrence.
    # The last axis indexes actual row IDs. The three statistics are count, BS numerator, evoC sum.
    # Explicit arrays keep genomic overlaps distinct from independent biological replication.
    library=np.zeros((4,4,3,max_id),dtype="f8")
    paired=np.zeros((4,4,4,max_id),dtype="f8")
    common=np.zeros((4,6,max_id),dtype="f8")
    for chrom in AUTO:
        d=sites("atac",chrom)
        d=d[d.complete]
        w=d[[f"{s}_{t}" for s in SAMPLES for t in ["m","u"]]].to_numpy().reshape(-1,4,2)
        n=w.sum(-1)
        ev=d[ecolumns()[16:]].to_numpy().reshape(-1,2,4,2).sum(3).mean(2)/1000
        ev_all=ev.mean(1)
        ev_delta=ev[:,1]-ev[:,0]
        idx=d.idx.to_numpy()
        zone=np.searchsorted([200,500,2000],np.abs(d.dist.to_numpy()))
        assert np.array_equal(anchors.iloc[idx].row,d.row.to_numpy())
        # Coverage-weighted by observed read opportunities within each sample.
        for i in range(4):
            for k,v in enumerate((n[:,i],w[:,i,0],ev_all*n[:,i])):
                np.add.at(library[i,:,k],(zone,idx),v)
        # Require exact shared dyads in each WT/KO pair. One mean fraction per library and dyad.
        rate=np.divide(w[:,:,0],n,out=np.zeros_like(n,dtype=float),where=n>0)
        for b,(i,j) in enumerate(PAIRS):
            good=(n[:,i]>0)&(n[:,j]>0)
            ij=(zone[good],idx[good])
            for k,v in enumerate((1,rate[good,i],rate[good,j],ev_delta[good])):
                np.add.at(paired[b,:,k],ij,v)
        keep=(n>0).all(axis=1)
        ij=(zone[keep],idx[keep])
        for k,v in enumerate([1,*rate[keep].T,ev_delta[keep]]):
            np.add.at(common[:,k],ij,v)
    np.savez_compressed(MATRIX/"wgbs.npz",library=library,paired=paired,common=common,rows=anchors.row.to_numpy())
    return anchors,library,paired,common

def gather():
    anchors,library,paired,common=wgbs_by_locus()
    rows=[];pairs=[];shared=[]
    for subset in ["primary","isolated","distal","no_chr6_8","more_CpGs"]:
        full={"primary":np.ones(len(anchors),bool),"isolated":anchors.isolated,
              "distal":(anchors.tss_dist>2000)&~anchors.cgi,
              "no_chr6_8":~anchors.chrom.isin(["chr6","chr8"]),
              "more_CpGs":(anchors.n_core>=3)&(anchors.n_flank>=6)}[subset]
        for direction in ["gain","loss","other"]:
            pick=(full & anchors.direction.eq(direction)).to_numpy()
            for k,zone in enumerate(REGIONS):
                label=dict(subset=subset,group=direction,zone=zone,n_peaks=pick.sum())
                for i,sid in enumerate(SAMPLES):
                    n,m,ev=library[i,k][:,pick]
                    valid=n>0
                    assert valid.sum()>0
                    rows.append({**label,"sample":sid,"genotype":sid.split("_")[0],"n_peaks_hit":valid.sum(),
                       "n_observed":int(n.sum()),"modified":int(m.sum()),"bs_percent":100*m.sum()/n.sum(),
                       "peak_weight":100*np.mean(m[valid]/n[valid]),"pooled_evoC_expected":100*ev.sum()/n.sum(),
                       "adjusted":100*(m.sum()-ev.sum())/n.sum()})
                for b,(i,j) in enumerate(PAIRS):
                    n,c,m,ed=paired[b,k][:,pick]
                    valid=n>0
                    assert valid.sum()>0
                    pairs.append({**label,"ctrl":SAMPLES[i],"mut":SAMPLES[j],"n_peaks_hit":valid.sum(),"n_shared_cpg":int(n.sum()),
                        "bs_wt":100*c.sum()/n.sum(),"bs_mut":100*m.sum()/n.sum(),"delta":100*(m-c).sum()/n.sum(),
                        "evoc_delta":100*ed.sum()/n.sum(),"delta_per_peak":100*np.mean((m-c)[valid]/n[valid]),
                        "evoc_per_peak":100*np.mean(ed[valid]/n[valid])})
                tot=common[k][:,pick].sum(1)
                assert tot[0]>0
                shared.append({**label,"n_shared_cpg":int(tot[0]),"n_peaks_hit":(common[k,0,pick]>0).sum(),
                          **dict(zip(SAMPLES,100*tot[1:5]/tot[0])),"evoc_delta":100*tot[5]/tot[0],
                          "delta":50*(tot[3]+tot[4]-tot[1]-tot[2])/tot[0]})
    for table,name in [(rows,"library"),(pairs,"pair"),(shared,"all_four")]:
        x=pd.DataFrame(table)
        write(x,DIR/f"wgbs_{name}.tsv")
        print(name,x.query("subset=='primary' and zone in ['core','flank'] and group!='other'").round(3).to_string(index=False))
    y=pd.DataFrame(rows)
    val=["bs_percent","peak_weight","pooled_evoC_expected","adjusted"]
    a=y.groupby(["subset","group","zone","genotype"])[val].mean().unstack("genotype")
    delta=a.xs('mut',axis=1,level=1)-a.xs('ctrl',axis=1,level=1)
    write(delta.reset_index(),DIR/"wgbs_delta.tsv")
    print(delta.loc["primary"].round(3))

if __name__=="__main__":
    gather()
