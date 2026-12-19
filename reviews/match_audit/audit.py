# reviews/match_audit/audit.py
"""Check original assignments and ask what is hidden by equal control window means."""
from extract import A, D, I, LIB, M, S, digest, version
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import scipy
from scipy.stats import t

def source():
    compact=A/"windows.parquet"
    wanted=pd.read_csv(A/"panel_files.tsv",sep="\t").set_index("file")
    digest(compact,wanted.at[compact.name,"sha256"])
    z=pd.read_parquet(compact,use_threads=False)
    assert z.index.equals(pd.RangeIndex(len(z)))
    # Reclassify from raw pool and relative-signal summaries.
    k=(z.k4_pool>=10)&(z.k4_d>.5)
    r=(z.ring_pool>=10)&(z.ring_d>.5)
    a=(z.ac_pool>=10)&(z.ac_d<-.5)
    assert (k==z.flag_k4).all() and (r==z.flag_ring).all() and (a==z.flag_ac_loss).all()
    assert (z.flag_both==(r&k)).all()
    digest(S)
    with np.load(S) as x:
        site,pos,code,count=[x[f] for f in ["site","pos","code","counts"]]
    np.testing.assert_array_equal(pos//500*500,z.start.values[site])
    assert (np.diff(site)>=0).all() and np.all(code>=0)
    n=np.bincount(site,minlength=len(z))
    mask=z.filter(regex=r"^gain\d\d$").any(axis=1)&(z.flag_both^a)
    np.testing.assert_array_equal(n,z.n*mask)
    chrom=z.chrom.str[3:].astype(int).values[site]
    assert (np.diff(chrom*10**9+pos)>0).all()
    depth=count[:,:,2]+count[:,:,3]
    data={name:100.*count[:,:,i]/depth for i,name in enumerate(["mc","hmc","total"])}
    input_names=["gain_quadratic_main_assignments.tsv.gz","gain_quadratic_main_weights.parquet",
                 "calibration_gain_quadratic.tsv","gain_quadratic_main_support.tsv.gz"]
    files=[M/f for f in input_names]
    for p in files:digest(p)
    actual=pd.read_csv(files[0],sep="\t")
    weights=pd.read_parquet(files[1],use_threads=False)
    assert (weights.contrast=="KR_vs_Ac").all() and weights.weight.gt(0).all()
    calibration=pd.read_csv(files[2],sep="\t")
    support=pd.read_csv(files[3],sep="\t")
    return z,site,chrom,pos,code,data,depth,actual,weights,calibration,support

def check_pools(row):
    # Derive the assignments using the actual metadata and names.
    _,_,screen,sex=row.name.split("_")
    a,b=[int(i) for i in screen]
    early=LIB.sample_id.str.endswith("-"+str(a))&LIB.stage.eq("P12")
    late=LIB.batch.eq(b)&LIB.stage.eq("adult")
    sel=LIB.condition.eq("control")&(early|late)
    hold=LIB.sex.str[0].str.upper().eq(sex)&~(early|late)
    train=~hold&~(early|late)&LIB.condition.eq("control")
    assert ",".join(map(str,LIB.offset[sel]))==row.selection
    assert LIB.offset[train].tolist()==[row.calibration_early,row.calibration_adult]
    assert LIB.offset[hold].tolist()==[row.held_early,row.held_early+4,row.held_adult,row.held_adult+4]
    assert len(LIB[sel|train|hold])==10
    ids=LIB.offset[sel|train]
    return screen,sex,ids[ids<8].tolist(),ids[ids>=8].tolist()

def observations(data,i,j):
    d={}
    for name,u in data.items():
        y,m,x,v=u[:,[i,i+4,j,j+4]].T
        d.update({name+"_P12_ctrl":y,name+"_adult_ctrl":x,name+"_adult_mut":v,
                  name+"_P12":m-y,name+"_adult":v-x,name+"_interaction":(v-x)-(m-y),
                  name+"_normal":x-y})
    return d

def em_sample(chrom,pos,code):
    sys.path.insert(0,str(I/"em_strands"))
    import release
    digest(Path(release.__file__))
    table,v,depth,_=release.decode(emit=False)
    # Link names through the independent export table, irrespective of ordering.
    names=pd.read_csv(I/"em_strands/results/export.tsv",sep="\t")
    names=names.query("strand=='plus'").set_index("evoC").loc[LIB.sample_id.iloc[8:],"sample"]
    order=[release.SAMPLES.index(j) for j in names]
    print("EM order by adult evoC offset",names.tolist(),order)
    target=table.chrom.str[3:].astype(int).values*10**9+table.pos0.values
    iloc=pd.Index(target).get_indexer(chrom*10**9+pos)
    hit=(iloc>=0)&table["tail"].values[iloc]
    np.testing.assert_array_equal(table.code.values[iloc[hit]],code[hit])
    valid=np.where(hit,depth.min((1,2))[iloc],0)
    return v[iloc][:,order],valid

def centered(x,site):
    n=np.bincount(site)
    return x-np.bincount(site,x)[site]/n[site]

def rank_weights(values,site):
    # A tied group covering [l,r) in a window's empirical distribution
    # receives the overlap of that interval with the selected third.
    u=pd.Series(np.round(values,8)).groupby(site)
    n=np.bincount(site)[site]
    l=(u.rank(method="min").to_numpy()-1)/n
    r=u.rank(method="max").to_numpy()/n
    high=3*np.maximum(r-np.maximum(l,2/3),0)/(r-l)
    low=3*np.maximum(np.minimum(r,1/3)-l,0)/(r-l)
    for frac in [low,high]:
        np.testing.assert_allclose(np.bincount(site,frac),np.bincount(site),atol=1e-7)
    return low,high

def exact_weight(base,arm,word,profile,width):
    # Equalize empirical stratum mass without a parametric model.
    levels=100//width
    cell=word.astype("i8")
    for p in profile:
        cell=levels*cell+np.minimum((np.round(p,8)//width).astype("i8"),levels-1)
    _,key=np.unique(cell,return_inverse=True)
    mass=np.stack([np.bincount(key,base*(arm==i)) for i in [0,1]])
    overlap=mass.min(axis=0)
    denom=mass[arm.astype(int),key]
    factor=np.divide(overlap[key],denom,where=denom>0,out=np.zeros(len(base)))
    w=base*factor
    for i in [0,1]:
        np.testing.assert_allclose(np.bincount(key,w*(arm==i)),overlap,atol=1e-10)
    return w,np.count_nonzero(overlap)

def selected(rows,s,sex,mode,method):
    return rows.loc[(rows.early==int(s[0]))&(rows.adult==int(s[1]))&
                    (rows.test_sex==sex)&(rows["mode"]==mode)&(rows.model==method)]

def estimate(y,w,chrom):
    # Leave one entire chromosome out, conditional on the fit and assignments.
    assert (w>0).any() and w.min()>=0
    means=w@y/w.sum()
    by_chr=np.bincount(chrom,w,minlength=20)[1:]
    cuts=np.r_[0,chrom.searchsorted(np.arange(2,20)),len(w)]
    parts=np.stack([w[i:j]@y[i:j] for i,j in zip(cuts[:-1],cuts[1:])])
    jack=(means*w.sum()-parts)/(w.sum()-by_chr[:,None])
    return np.vstack((means,jack))

class Results:
    def __init__(self,site,chrom,arm):
        self.site=site
        self.chrom=chrom
        self.arm=arm
        self.results={}
        self.support=[]
        self.check=[]

    def add(self,tag,s,sex,y,weight,cells=None):
        names=list(y)
        mat=np.array(list(y.values())).T
        assert np.isfinite(mat[weight>0]).all()
        if np.isnan(mat).any():mat[weight==0]=0
        out={}
        for label,arm in [("KR",self.arm),("Ac",~self.arm)]:
            w=weight*arm
            out[label]=estimate(mat,w,self.chrom)
            window=np.bincount(self.site,w)
            self.support.append(dict(test=tag,screen=s,sex=sex,arm=label,
                   dyads=np.count_nonzero(w),windows=np.count_nonzero(window),
                   ess_windows=w.sum()**2/np.sum(window**2),max_window=window.max()/w.sum(),
                   mass=w.sum(),cells=cells))
        out["contrast"]=out["KR"]-out["Ac"]
        for arm,v in out.items():
            key=(tag,arm)
            self.results.setdefault(key,{})[(s,sex)]=(v,names)
        return out

    def subtract(self,name,a,b):
        for arm in ["KR","Ac","contrast"]:
            left,right=(self.results[tag,arm] for tag in [a,b])
            for key,(va,na) in left.items():
                vb,nb=right[key]
                assert na==nb
                self.results.setdefault((name,arm),{})[key]=(va-vb,na)

    def save(self):
        effects=[]
        assignments=[]
        for (tag,arm),entries in self.results.items():
            assert len(entries)==8
            x=np.stack([v for v,n in entries.values()])
            assert np.isfinite(x).all()
            names=next(iter(entries.values()))[1]
            assert all(n==names for v,n in entries.values())
            mean=x.mean(0)
            se=np.sqrt((18/19)*np.sum((mean[1:]-mean[1:].mean(0))**2,axis=0))
            radius=t.ppf(.975,18)*se
            for j,field in enumerate(names):
                effects.append(dict(test=tag,arm=arm,measure=field,estimate=mean[0,j],
                       lo=mean[0,j]-radius[j],hi=mean[0,j]+radius[j],
                       smallest=x[:,0,j].min(),largest=x[:,0,j].max()))
            for (s,sex),(v,n) in entries.items():
                assignments.append(dict(test=tag,arm=arm,screen=s,sex=sex,adult_batch=3-int(s[1]),
                                        **dict(zip(names,v[0]))))
        for fname,data in [("effects",effects),("assignments",assignments),("support",self.support),("reproduction",self.check)]:
            df=pd.DataFrame(data)
            df.to_csv(D/(fname+".tsv"),sep="\t",index=False,na_rep="NA",float_format="%.12g")
        print(pd.DataFrame(effects).query("arm=='contrast' and measure in ['total_adult','EM_adult','total_adult_ctrl']").pivot(
              index="test",columns="measure",values="estimate").round(3).to_string())

def main():
    version()
    print("scipy",scipy.__version__)
    digest(D/"extract.py")
    z,site,chrom,pos,code,data,depth,actual,weights,calibration,support=source()
    em,minimum=em_sample(chrom,pos,code)
    n=z.n.to_numpy()[site]
    arm=z.flag_both.to_numpy()[site]
    results=Results(site,chrom,arm)
    four=(code//16)%16
    # The 8-mer word encodes positions [-3,-2,-1,+2,+3,+4] as base-4 digits.
    def on_subset(w,ok):
        use=np.bincount(site,ok)[site]
        return np.divide(w*ok*n,use,where=use>0,out=np.zeros(len(w)))

    for row in calibration.itertuples():
        s,sex,pre,post=check_pools(row)
        i,j=row.held_early,row.held_adult
        print("assignment",s,sex,pre,post,"evaluation",i,j)
        assert (z["gain"+s].sum()==row.n)
        chosen=z["gain"+s].to_numpy()[site]
        y=observations(data,i,j)
        profile=[data[k][:,pools].mean(axis=1) for k in ["total","hmc"] for pools in [pre,post]]
        develop=profile[1]-profile[0]
        low,high=rank_weights(develop,site)
        covars=dict(zip(["ref_P12","ref_adult","ref_hmc_P12","ref_hmc_adult"],profile))
        checks={}
        # Endpoint heterogeneity shared between the three references and a
        # held-out control. Center within window before taking the product.
        for label,pred,obs in zip(["P12","adult","P12h","adulth","normal"],profile+[develop],
                ["total_P12_ctrl","total_adult_ctrl","hmc_P12_ctrl","hmc_adult_ctrl","total_normal"]):
            checks["cov_"+label]=centered(pred,site)*centered(y[obs],site)
        for label,index in [("P12",i),("adult",j)]:
            for gt,offset in [("ctrl",0),("mut",4)]:
                checks[f"depth_{label}_{gt}"]=depth[:,index+offset]
            checks[f"log2_depth_change_{label}"]=np.log2(depth[:,index+4]/depth[:,index])
        checks["pass5"]=(depth.min(1)>=5)*100.
        em_ctrl,em_mut=em[:,j-8],em[:,j-4]
        delta=em_mut-em_ctrl
        response={**y,"EM_ctrl":em_ctrl.mean(1),"EM_mut":em_mut.mean(1),
                  "EM_adult":delta.mean(1),"EM_minus_evoC":delta.mean(1)-y["total_adult"],
                  "EM_plus":delta[:,0],"EM_minus":delta[:,1]}
        for mode,model in [("core","calibrated"),("core","fine"),("common","calibrated"),
                           ("common","normal"),("common","full")]:
            tag=mode+"_"+model
            w=selected(weights,s,sex,mode,model).set_index("site")
            assert w.index.is_unique and z.loc[w.index,"gain"+s].all()
            np.testing.assert_array_equal(z.loc[w.index,"flag_both"],w["case"])
            by_cell=w.groupby(["cell","case"]).weight.sum().unstack()
            assert not by_cell.isna().to_numpy().any()
            np.testing.assert_allclose(by_cell[False],by_cell[True],atol=1e-8)
            window=w.weight.reindex(z.index,fill_value=0).values
            base=window[site]/n
            assert not base[~chosen].any()
            frozen=results.add(tag,s,sex,{**y,**covars,**checks},base)
            tab=selected(actual,s,sex,mode,model).set_index("arm")
            diag=selected(support,s,sex,mode,model).iloc[0]
            for name,src in [("KR","case"),("Ac","other"),("contrast","difference")]:
                if name!="contrast":
                    group=window[z.flag_both.to_numpy()==(name=="KR")]
                    np.testing.assert_allclose(group.sum(),1.,atol=1e-10)
                    np.testing.assert_allclose(1./sum(group**2),diag["ess_case" if name=="KR" else "ess_control"])
                d=frozen[name][0,:len(y)]-tab.loc[src,list(y)].to_numpy(float)
                assert np.max(np.abs(d))<1.e-5
                results.check.append(dict(screen=s,sex=sex,model=tag,arm=name,checks=len(y),
                                   max_abs_err=np.abs(d).max(),worst=list(y)[np.abs(d).argmax()]))
            if tag in ["core_calibrated","common_full"]:
                for minimum_calls in [1,3,5]:
                    w_sub=on_subset(base,minimum>=minimum_calls)
                    results.add(f"{tag}_EM{minimum_calls}",s,sex,response,w_sub)
            if tag!="core_calibrated":continue
            results.add("depth5",s,sex,y,on_subset(base,depth.min(1)>=5))
            for label,fraction in [("low",low),("high",high)]:
                results.add("rank_"+label,s,sex,{**y,**covars},base*fraction)
            # Independent matching variant starts from equal mass per window.
            plain=chosen.astype(float)/n
            for ka in [True,False]:
                plain[arm==ka]/=plain[arm==ka].sum()
            for start,init in [("weighted",base),("plain",plain)]:
                for word,length,width in [(four,4,10),(code,8,20),(code,8,10)]:
                    matched,cells=exact_weight(init,arm,word,profile,width)
                    results.add(f"{start}_word{length}_bin{width}",s,sex,
                                {**y,**covars},matched,cells)
    results.subtract("rank_high_minus_low","rank_high","rank_low")
    results.save()

if __name__=="__main__":
    main()
