# investigations/polycomb/code/helpers.py
"""Common paths and matching functions for the H3K27me3 investigation."""
from common import *
from measure import fetch,tracks
from regions import clean
import scipy.stats as st

HERE=Path(os.environ["PC"])
TAB=HERE/"results"
FIG=HERE/"figures"
RET=Path(os.environ["PCWORK"])
SCRATCH=Path(os.environ["TMPDIR"])
DPA=L/"workdir/DPA"
CONS=L/"workdir/Func_annotation_v2/subtracted_bedfiles/consensus"
PATHS={
    "paper":P/"astra-sources/research/bap1-paper.md",
    "me3ac":one(DPA/"in_K27ac/K27me3_inK27ac_Bap1_adult","[A-Z]*diffbind_results.txt"),
    "acac":one(DPA/"in_K27ac/K27ac_inK27ac_Bap1_adult","[A-Z]*diffbind_results.txt"),
    "atacac":one(DPA/"in_K27ac/ATAC_inK27ac_Bap1","[A-Z]*diffbind_results.txt"),
    "dbme3_up":CONS/"adult_DPA/default_summits/adult_K27me3_up.bed",
    "dbme3_down":CONS/"adult_DPA/default_summits/adult_K27me3_down.bed",
    "dbme3":one(DPA/"fin_forfigures/H3K27me3_adult_BAP1","[A-Z]*diffbind_results.txt"),
    "me3samples":DPA/"samplesheets/K27me3samples_instance_peaksonly.csv",
    "dbr":DPA/"diffbind_peaklist_summits_false.R",
    "dbap":DPA/"ap_ml_diffbind_peaklist_summits_false.R",
    "normal_ac":DPA/"consensus_peaksets/220310index25H3K27acLatePeakRegions_subtracted.bed",
    "normal_me3":DPA/"consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed",
    "P60_ac":DPA/"consensus_peaksets/P60_ctrl_K27ac.bed",
    "P60_me3":DPA/"consensus_peaksets/P60_ctrl_K27me3.bed",
    "epi_ac":CONS/"Epi/K27ac_ctrl.bed","epi_me3":CONS/"Epi/K27me3_ctrl.bed",
    "epi_ac_mut":CONS/"Epi/K27ac_mut.bed","epi_me3_mut":CONS/"Epi/K27me3_mut.bed",
    "epi_ac_union":CONS/"Epi/K27ac_consensus.bed","epi_me3_union":CONS/"Epi/K27me3_consensus.bed",
    "P12_ac":CONS/"P12/P12_K27ac_ctrl.bed","P12_me3":CONS/"P12/P12_K27me3_ctrl.bed",
}
LIB=tracks()
def tracknames(mark,gt,stage="adult"):
    return LIB.loc[LIB.mark.eq(mark)&LIB.condition.eq(gt)&LIB.stage.eq(stage)&LIB.role.isin(["primary","reference"]),"track"].to_list()

def quad(x):
    return dict(n=len(x),gain=int(((x.FDR<0.05)&(x.Fold>0)).sum()),loss=int(((x.FDR<0.05)&(x.Fold<0)).sum()),
                above0=int((x.Fold>0).sum()),below0=int((x.Fold<0).sum()),median=x.Fold.median(),
                q10=x.Fold.quantile(0.1),q90=x.Fold.quantile(0.9))

def db(which):
    if which=="dbme3":
        # This particular 401 bp table has no header. Verify its layout by the two exported coordinate lists.
        x=read(PATHS[which],header=None,names=read(PATHS["me3ac"],nrows=0).columns).rename(columns={"seqnames":"chrom"})
        assert x.width.eq(401).all()
        for condition,sign in [("up",1),("down",-1)]:
            y=bed(PATHS["dbme3_"+condition])
            assert y.equals(x.loc[(x.FDR<.05)&(x.Fold*sign>0)&clean(x).clean,COLUMNS].reset_index(drop=True))
    else:
        x=read(PATHS[which]).rename(columns={"seqnames":"chrom"})
    assert (x.end-x.start+1==x.width).all() and not x.duplicated(COLUMNS).any()
    assert ((x.FDR>=.05)|((x.Conc_mut-x.Conc_ctrl)*x.Fold>0)).all()
    x["start"]-=1
    return x

def point(x):
    return x.assign(start=x.center,end=x.center+1)[COLUMNS]

def counts(x,y):
    n=np.zeros(len(x),int)
    for c,i in x.groupby("chrom").indices.items():
        r=y[y.chrom==c]
        n[i]=np.searchsorted(np.sort(r.start),x.iloc[i].end,"left")-np.searchsorted(np.sort(r.end),x.iloc[i].start,"right")
    return n

def find_overlaps(x,y):
    """Index pairs for query and target. Suitable for moderate-sized, sparse panels."""
    out=[]
    for c,i in x.groupby("chrom").indices.items():
        j=np.flatnonzero(y.chrom.to_numpy()==c)
        if not len(j):continue
        a,b=x.start.to_numpy()[i],x.end.to_numpy()[i]
        u,v=y.start.to_numpy()[j],y.end.to_numpy()[j]
        ar=np.argsort(u,kind="stable")
        u,v,j=u[ar],v[ar],j[ar]
        lo=np.searchsorted(np.maximum.accumulate(v),a,side="right")
        hi=np.searchsorted(u,b,side="left")
        m=hi-lo
        assert (m>=0).all()
        ii=np.repeat(np.arange(len(m)),m)
        jj=(lo-m.cumsum()+m)[ii]+np.arange(len(ii))
        keep=a[ii]<v[jj]
        out.append(np.c_[i[ii[keep]],j[jj[keep]]])
    if not out:return np.empty((0,2),int)
    ans=np.concatenate(out)
    assert np.array_equal(np.bincount(ans[:,0],minlength=len(x)),counts(x,y))
    return ans
