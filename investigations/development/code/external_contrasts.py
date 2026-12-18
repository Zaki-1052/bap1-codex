# investigations/development/code/external_contrasts.py
"""Library-resolved tests of Bap1 effects at independently chosen developmental loci."""
from public_peaks import LARGE,OUTD
from measure import *
from scipy.stats import t,rankdata
from itertools import combinations,product
from functools import lru_cache
from scipy.special import expit

PRIMARY=tracks().query("role=='primary'").copy().reset_index(drop=True)
BIO=qc_samples()
STAGES={"P12":"early","early":"early","adult":"adult","P13":"P13"}
METH=["mc","hmc","sum"]
def readpanel(panel,w):
    return pd.read_parquet(LARGE/panel/f"{w}.parquet")

def groups(panel,d):
    # All genotype contrasts in this script use rules independent of Bap1 measurements.
    clean=d.clean.to_numpy()
    distal=clean&d.distal.to_numpy()
    no_ctcf=distal&~d.ctcf.to_numpy()&~d.ctcf_motif.to_numpy()
    if panel=="zic":
        spec={
          "Zic":(distal,d.zic_class),
          "Zic_proximal":(clean&~d.distal,d.zic_class),
          "Zic_noCTCF":(no_ctcf,d.zic_class),
          "Zic_noDHSchange":(distal&d.dhs_class.eq("Static"),d.zic_class),
          "Zic_noACchange":(distal&d.ac_class.eq("Static"),d.zic_class),
          "Zic_sameAC":(distal&d.ac_class.eq(d.zic_class),d.zic_class),
          "AC_noZicChange":(distal&d.zic_class.eq("Static"),d.ac_class)}
    elif panel=="frank":
        spec={
          "AC":(distal,d.ac_class),
          "AC_proximal":(clean&~d.distal,d.ac_class),
          "AC_noCTCF":(no_ctcf,d.ac_class),
          "AC_noZic":(distal&d.no_zic,d.ac_class),
          "AC_bothZic":(distal&d.zic_class.eq("Both"),d.ac_class),
          "AC_bothDHS":(distal&d.dhs_class.eq("Both"),d.ac_class),
          "AC_bothDHSnoZic":(distal&d.dhs_class.eq("Both")&d.no_zic,d.ac_class),
          "AC_bothCulture":(distal&d.culture_class.eq("Both"),d.ac_class),
          "AC_bothDHS_noCTCF":(no_ctcf&d.dhs_class.eq("Both"),d.ac_class),
          "AC_sameDHS":(distal&d.dhs_class.eq(d.ac_class),d.ac_class),
          "AC_isolated":(distal&d.isolated,d.ac_class),
          "DHS":(distal,d.dhs_class),
          "DHS_neitherAC":(distal&d.ac_class.eq("Neither"),d.dhs_class),
          "DHS_bothAC":(distal&d.ac_class.eq("Both"),d.dhs_class),
          "DHS_culture":(distal,d.culture_class),
          "DHS_sameCulture":(distal&d.culture_class.eq(d.dhs_class),d.dhs_class),
          "DHS_summits":(distal,d.summit_class),
          "Zic":(distal,d.zic_class),
          "Zic_bothDHS":(distal&d.dhs_class.eq("Both"),d.zic_class),
          "Zic_sameAC":(distal&d.ac_class.eq(d.zic_class),d.zic_class),
          "Zic_neitherAC":(distal&d.ac_class.eq("Neither"),d.zic_class)}
    else:
        raise ValueError(panel)
    for name,(ok,label) in spec.items():
        a=np.flatnonzero(ok & label.eq("Early"))
        b=np.flatnonzero(ok & label.eq("Late"))
        if min(len(a),len(b))<30:
            print("not enough anchors",name,len(a),len(b),flush=True)
            continue
        yield name,a,b

def interval(b,se,df):
    half=t.ppf(.975,df)*se
    return dict(delta=b,se=se,df=df,lo=b-half,hi=b+half,p=2*t.sf(abs(b/se),df))

@lru_cache(maxsize=None)
def weights(groups,gt):
    """Exchangeable library contrasts within the known batches or strata, if any."""
    groups=np.asarray(groups)
    gt=np.asarray(gt)
    choices=[]
    for s in np.unique(groups):
        ix=np.where(groups==s)[0]
        case=(gt[ix]==1).sum()
        assert len(ix)==2*case
        choices.append(list(combinations(ix,case)))
    y=np.zeros((np.prod([len(x) for x in choices],dtype=int),len(gt)))
    for i,z in enumerate(product(*choices)):
        y[i,np.concatenate(z)]=1
    return (y*2-1)/(len(gt)/2)

def test(y,gt,groups=None):
    y=np.asarray(y,dtype=float)
    gt=np.asarray(gt,dtype=int)
    assert y.shape==gt.shape and np.isfinite(y).all() and set(gt)=={0,1}
    a,b=y[gt==0],y[gt==1]
    assert len(a)==len(b)
    effect=b.mean()-a.mean()
    if groups is None:
        groups=np.ones(len(y),dtype=int)
    groups=np.asarray(groups)
    if len(np.unique(groups))>1:
        cov=pd.get_dummies(groups,drop_first=False).to_numpy(dtype=float)
        xx=np.column_stack([gt,cov])
        iv=np.linalg.inv(xx.T@xx)
        coef=iv@xx.T@y
        assert np.isclose(coef[0],effect)
        df=len(y)-xx.shape[1]
        se=np.sqrt(((y-xx@coef)**2).sum()/df*iv[0,0])
    else:
        va,vb=np.var(a,ddof=1)/len(a),np.var(b,ddof=1)/len(b)
        df=(va+vb)**2/(va*va/(len(a)-1)+vb*vb/(len(b)-1))
        se=np.sqrt(va+vb)
    results=interval(effect,se,df)
    w=weights(tuple(groups),tuple(gt))
    permutations=w@y
    assert (np.abs(permutations-effect)<1e-9).any()
    results.update(n_ctrl=len(a),n_mut=len(b),wt=a.mean(),mut=b.mean(),min_pair=b.min()-a.max(),max_pair=b.max()-a.min(),
                  n_perm=len(w),p_perm=np.mean(abs(permutations)>=abs(effect)-1e-10))
    return results

def compare(stats,a,b):
    u,v=stats[a],stats[b]
    var1,var2=u["se"]**2,v["se"]**2
    df=(var1+var2)**2/(var1**2/u["df"]+var2**2/v["df"])
    return interval(v["delta"]-u["delta"], np.sqrt(var1+var2),df)

def run_panel(panel):
    anchors=readpanel(panel,"anchors")
    sets=list(groups(panel,anchors))
    lib=[];est=[];stage_changes=[];methyl=[];epilib=[]
    samples=PRIMARY.track.to_list()
    groups_index=PRIMARY.groupby(["mark","stage"]).indices
    for win in ["core","near","local","regional"]:
        table=readpanel(panel,win)
        assert np.array_equal(table.index_anchor,anchors.index)
        x=table[samples].to_numpy(dtype="f8")
        y=cgrates(table)*100
        y=np.concatenate([y,y.sum(axis=-1,keepdims=True)],axis=2)
        if win=="core":
            prev=y
        if win=="near":
            n0=table.ncg.to_numpy()
            inner=np.nan_to_num(y)*n0[:,None,None]
        if win=="local":
            nf=table.ncg.to_numpy()-n0
            flank=(np.nan_to_num(y)*table.ncg.to_numpy()[:,None,None]-inner)
            flank/=np.where(nf>0,nf,np.nan)[:,None,None]
        if win=="near":
            ranks=np.column_stack([rankdata(v)/len(v) for v in x.T])
        print(panel,win,len(table),flush=True)
        for name,i,j in sets:
            tag=dict(panel=panel,subset=name,window=win,n_early=len(i),n_late=len(j))
            m0=x[i].mean(0);m1=x[j].mean(0)
            assert np.all(m0>0)&np.all(m1>0)
            ratio=np.log2(m1/m0)
            assays={"log2_ratio":ratio}
            if win=="near":
                assays.update(rank_pp=100*(ranks[j].mean(0)-ranks[i].mean(0)),
                    mean_log=np.log2(x[j]+.25).mean(0)-np.log2(x[i]+.25).mean(0))
            for method,values in assays.items():
                results={}
                for (mark,age),indices in groups_index.items():
                    subset=PRIMARY.iloc[indices]
                    t0=test(values[indices],subset.condition.eq("mut"),subset.batch)
                    results[(mark,age)]=t0
                    est.append({**tag,"mark":mark,"stage":age,"method":method,**t0})
                    for k in indices:
                        lib.append({**tag,"track":samples[k],"method":method,"early_signal":m0[k],"late_signal":m1[k],"value":values[k]})
                for mark,age in results:
                    if age=="adult" or (mark,"adult") not in results:continue
                    interaction=compare(results,(mark,age),(mark,"adult"))
                    stage_changes.append({**tag,"mark":mark,"younger_stage":age,"method":method,**interaction})
            fractions={win:y}
            if win=="local":
                fractions.update(flank=flank,flank_matched=np.where(np.isfinite(prev),flank,np.nan),
                                 core_matched=np.where(np.isfinite(flank),prev,np.nan),core_minus_flank=prev-flank)
            for region,mat in fractions.items():
                for label,k in [("early",i),("late",j)]:
                    sel=k[np.isfinite(mat[k]).all(axis=(1,2))]
                    z=mat[sel].mean(0)
                    if label=="early":
                        first=z;count=len(sel)
                    for h,m in enumerate(METH):
                        for b in range(16):
                            epilib.append({**tag,"region":region,"mark":m,"class":label,"n":len(sel),"sample":BIO.sample_id.iloc[b],"value":z[b,h]})
                for h,m in enumerate(METH):
                    for label,v,ns in [("early",first,count),("late",z,len(sel)),("late_minus_early",z-first,np.nan)]:
                        results={}
                        details={**tag,"region":region,"mark":m,"class":label,"n":ns,"n_early_supported":count,"n_late_supported":len(sel)}
                        for age in ["P12","adult"]:
                            meta=BIO[BIO.stage==age]
                            # P12 has one batch. Adult pairs are balanced within both sex and batch.
                            tr=test(v[meta.index,h],meta.condition.eq("mutant"),meta.sex+"_"+meta.batch.astype(str))
                            results[age]=tr
                            methyl.append({**details,"stage":age,**tr})
                        methyl.append({**details,"stage":"interaction",**compare(results,"P12","adult")})
    for key,rows in [("tracks",lib),("contrasts",est),("interactions",stage_changes),("CG",methyl),("CG_libraries",epilib)]:
        q=pd.DataFrame(rows)
        write(q,OUTD/f"{panel}_{key}.tsv.gz",float_format="%.10g")
        if key=="contrasts":
            print(q.query("method=='log2_ratio' and window=='near' and stage=='adult'").pivot(index="subset",columns="mark",values="delta").round(3).to_string())
        if key=="CG":
            print(q.query("region=='core_minus_flank' and stage=='adult' and mark=='hmc'").pivot(index="subset",columns="class",values="delta").round(3).to_string())

if __name__=="__main__":
    import sys
    run_panel(sys.argv[1])
