# investigations/development/code/preference_controls.py
"""Is the H3K27ac time interaction selective or explained by general changes in contrast?"""
from external_contrasts import *
from scipy.stats import spearmanr
from itertools import combinations

def split_indices(data):
    """Use two WT libraries for background construction, and all disjoint WT for evaluation."""
    ctrl=np.where(data.condition.eq("ctrl"))[0]
    mut=np.where(data.condition.eq("mut"))[0]
    batch=data.batch.to_numpy()
    for a in combinations(ctrl,2):
        if len(set(batch))>1 and len(set(batch[list(a)]))!=2:
            continue
        yield np.array(a),np.setdiff1d(ctrl,a),mut

def overlap_weights(value,group,q):
    """Give both groups the same distribution of binned training-set signal on common support."""
    bins=pd.qcut(value,q,labels=False,duplicates="drop")
    mask=group.astype(bool)
    n0=np.bincount(bins,weights=~mask)
    n1=np.bincount(bins,weights=mask)
    # Arrays include all qcut bins. Overlap weights avoid extreme upweighting.
    prop=n1/(n0+n1)
    w=np.where(mask,1-prop[bins],prop[bins])
    out=[]
    for m in [~mask,mask]:
        v=w*m
        out.append(v/v.sum())
    return np.array(out)

def normsignal(mat):
    # Return two strictly ordered within-track normalizations and the untransformed measurements.
    q=np.column_stack([rankdata(v)/len(v) for v in mat.T])
    return {"raw":mat,"rank":100*q,"inverse_normal":stats_norm(q,len(q)),
            "log":np.log2(.25+mat)}

def stats_norm(q,n):
    from scipy.special import ndtri
    return ndtri(q*n/(n+1))

def main():
    anchor=readpanel("frank","anchors")
    tr=PRIMARY.query('mark=="ac"').reset_index(drop=True)
    table=readpanel("frank","near")
    val=table[tr.track].to_numpy(dtype=float)
    # Background centered on the same site, excluding 2kb on each side.
    bg=(20001*readpanel("frank","regional")[tr.track].to_numpy(dtype=float)-
        4001*readpanel("frank","local")[tr.track].to_numpy(dtype=float))/16000
    assert bg.min()>-1e-6
    scaled=normsignal(val)
    tests=[];utilities=[];replicates=[];support=[];assignment=[]
    for name,early,late in groups("frank",anchor):
        if name not in ["AC","AC_bothDHS","AC_noZic","DHS","Zic","Zic_neitherAC","AC_sameDHS","AC_bothCulture","AC_noCTCF"]:continue
        pick=np.r_[early,late]
        group=np.r_[np.zeros(len(early),int),np.ones(len(late),int)]
        bases={"raw_ratio":np.log2(val[late].mean(0)/val[early].mean(0)),
            "subtract_background":np.log2((val[late]-bg[late]).mean(0)/(val[early]-bg[early]).mean(0)),
            "background_only":np.log2(bg[late].mean(0)/bg[early].mean(0)),
            "local_enrichment":np.log2(val[late].mean(0)/val[early].mean(0))-np.log2(bg[late].mean(0)/bg[early].mean(0)),
            "winsor99":None}
        wv=np.minimum(val,np.quantile(val[anchor.clean],.99,axis=0))
        bases["winsor99"]=np.log2(wv[late].mean(0)/wv[early].mean(0))
        for key in ["rank","log","inverse_normal"]:
            bases[key]=scaled[key][late].mean(0)-scaled[key][early].mean(0)
        for key,z in bases.items():
            if not np.isfinite(z).all():
                print(name,key,"ratio undefined after subtracting background",flush=True)
                continue
            parts={}
            for age,it in tr.groupby("stage"):
                r=test(z[it.index],it.condition.eq("mut"),it.batch)
                tests.append(dict(subset=name,stage=age,method=key,**r))
                parts[age]=r
                for i in it.index:
                    replicates.append(dict(subset=name,method=key,track=tr.track.iloc[i],value=z[i]))
            rr=compare(parts,"P12","adult")
            tests.append(dict(subset=name,stage="interaction",method=key,**rr))
        for age,it in tr.groupby("stage"):
            data=it.reset_index(drop=True)
            sub=val[np.ix_(pick,it.index)]
            for ii,(train,ctrl,mut) in enumerate(split_indices(data)):
                tr0=sub[:,train].mean(1)
                for q in [1,10,50,100]:
                    w=overlap_weights(tr0,group,q)
                    base=dict(subset=name,stage=age,split=ii,n_bins=q)
                    signal=w@sub
                    support.append({**base,"train":",".join(data.track.iloc[train]),"ctrl":",".join(data.track.iloc[ctrl]),
                        "n_early":len(early),"n_late":len(late),"ess_early":1/(w[0]@w[0]),"ess_late":1/(w[1]@w[1]),
                        "train_gap":(w[1]-w[0])@tr0,"wt_gap":(signal[1,ctrl]-signal[0,ctrl]).mean()})
                    for key in ["raw_ratio","rank","log","inverse_normal"]:
                        raw=signal if key=="raw_ratio" else w@scaled[key][np.ix_(pick,it.index)]
                        outcome=np.log2(raw[1]/raw[0]) if key=="raw_ratio" else raw[1]-raw[0]
                        wt=outcome[ctrl].mean()
                        ko=outcome[mut].mean()
                        utilities.append({**base,"method":key,"wt":wt,"mut":ko,"delta":ko-wt,
                            "wt_train":outcome[train].mean(),"min_mut":outcome[mut].min(),"max_mut":outcome[mut].max()})
                    if name=="AC" and q==50:
                        assignment.append(pd.DataFrame(dict(anchor=pick,stage=age,split=ii,late=group,weight=w.sum(axis=0))))
    tests=pd.DataFrame(tests)
    write(tests,OUTD/"ac_sensitivity.tsv")
    write(pd.DataFrame(replicates),OUTD/"ac_sensitivity_libraries.tsv")
    write(pd.DataFrame(support),OUTD/"ac_holdout_support.tsv")
    write(pd.concat(assignment,ignore_index=True),OUTD/"ac_match_weights.tsv.gz",float_format="%.9g")
    d=pd.DataFrame(utilities)
    write(d,OUTD/"ac_holdout_all.tsv")
    s=d.groupby(["subset","n_bins","stage","method"]).agg(wt=("wt","mean"),mut=("mut","mean"),delta=("delta","mean"),
        minimum=("delta","min"),maximum=("delta","max"),folds=("split","size")).reset_index()
    write(s,OUTD/"ac_holdout.tsv")
    print(tests.query("subset=='AC'")[["method","stage","delta","lo","hi","p_perm"]].round(4).to_string(index=False))
    print(s.query("method=='raw_ratio' and n_bins in [1,50]").round(3).to_string(index=False))

if __name__=="__main__":
    main()
