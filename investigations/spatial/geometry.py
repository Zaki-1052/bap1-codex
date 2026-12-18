# investigations/spatial/geometry.py
"""Inspect where an absolute hydroxymethylation change differs from a change of composition."""
from site_panel import *
from scipy.stats import spearmanr

SEED=70124
def exact_rates():
    a=load_anchors()
    data=np.load(MATRIX/"atac_exact.npz")
    assert np.array_equal(data["rows"],a.row)
    n=data["counts"]
    sums=data["sums"].reshape(-1,4,16,2)
    y=np.divide(sums,10*n[...,None,None],out=np.full_like(sums,np.nan,dtype=float),where=n[...,None,None]>0)
    return a,n,components(y),sums

def ratio(m):
    # m last dimension: mc/hmc/sum
    return np.divide(100*m[...,1],m[...,2],out=np.full(m.shape[:-1],np.nan),where=m[...,2]>0)

def symmetric(m):
    """Decompose the mean group profile. Exact symmetric arithmetic identity, not flux."""
    f=ratio(m)/100
    a=f[...,2];b=f[...,3]
    sa=m[...,2,2];sb=m[...,3,2]
    contribution_s=(a+b)*(sb-sa)/2
    contribution_f=(sa+sb)*(b-a)/2
    obs=m[...,3,1]-m[...,2,1]
    assert np.allclose(obs,contribution_s+contribution_f)
    return dict(shift_in_sum=contribution_s,shift_in_share=contribution_f,total=obs,
                ctrl_h_share=100*a,mut_h_share=100*b,share_change=100*(b-a))

def decompose_profiles():
    d=read(DIR/"atac_profiles.tsv.gz")
    d=d[d.subset=="primary"].copy()
    allout=[]
    for (group,unit),x in d.groupby(["group","unit"]):
        y=np.stack([x[x.mark==k].sort_values("distance")[ALIAS].to_numpy() for k in MARKS],axis=-1)
        identity=symmetric(y)
        z=pd.DataFrame(identity)
        z["distance"]=np.sort(x.distance.unique())
        z["group"]=group
        z["unit"]=unit
        allout.append(z)
    write(pd.concat(allout),DIR/"profile_composition.tsv")

def genetic_concordance(u,v):
    return dict(cross_pearson=np.corrcoef(u,v)[0,1],cross_spearman=spearmanr(u,v).statistic,
                same_sign=(u*v>0).mean(),positive_both=((u>0)&(v>0)).mean(),
                negative_both=((u<0)&(v<0)).mean(),n=len(u))

def block_summary(x,chrom):
    """Chromosome resampling at fixed libraries. Represents genomic, not mouse, variation."""
    nn=np.array([sum(chrom==c) for c in AUTO])
    totals=np.array([x[chrom==c].sum(axis=0) for c in AUTO])
    draws=np.random.default_rng(SEED).multinomial(len(AUTO),np.repeat(1/len(AUTO),len(AUTO)),size=5000)
    return (draws@totals)/(draws@nn).reshape(-1,1)

def split_deltas(m):
    """Replicate the adult effect within each balanced sequencing batch."""
    return (m[:,[12,14]].mean(axis=1)-m[:,[8,10]].mean(axis=1),
            m[:,[13,15]].mean(axis=1)-m[:,[9,11]].mean(axis=1))

def genome_check():
    a,n,p,sums=exact_rates()
    out=[];signs=[];per=[];bychr=[];cross=[];shares=[];ages=[]
    for group,ix in a.groupby("direction").indices.items():
        for subset,mask in [("all",np.ones(len(ix),bool)),("higher_support",(n[ix,0]>=3)&(n[ix,2]>=6)),
                             ("isolated",a.isolated.to_numpy()[ix]),
                             ("distal",((a.tss_dist>2000)&~a.cgi&~a.ctcf_peak).to_numpy()[ix])]:
            rows=ix[mask]
            g=p[rows]
            chrom=a.chrom.to_numpy()[rows]
            head=dict(group=group,subset=subset,n=len(rows))
            d=describe(group_means(g[:,[0,2]]))
            c=d[:,0,1];f=d[:,1,1]
            hmc_positive=c[:,1]>1e-7
            hmc_negative=c[:,1]<-1e-7
            change=c[:,1]-f[:,1]
            for threshold in [0,1,2,5]:
                t=threshold+1e-7
                signs.append({**head,"threshold":threshold,
                    "core_h_up":(c[:,1]>t).sum(),"core_h_down":(c[:,1]<-t).sum(),
                    "core_both_up":((c[:,0]>t)&(c[:,1]>t)).sum(),
                    "core_both_down":((c[:,0]<-t)&(c[:,1]<-t)).sum(),
                    "flank_m_up_h_down":((f[:,0]>t)&(f[:,1]<-t)).sum(),
                    "h_up_core_down_flank":((c[:,1]>t)&(f[:,1]<-t)).sum(),
                    "h_down_core_up_flank":((c[:,1]<-t)&(f[:,1]>t)).sum(),
                    "contrast_positive":(change>t).sum(),"contrast_negative":(change<-t).sum(),
                    "positive_all4":((c[:,0]>t)&(f[:,0]>t)&(c[:,1]>t)&(f[:,1]<-t)).sum(),
                    "negative_all4":((c[:,0]<-t)&(f[:,0]<-t)&(c[:,1]<-t)&(f[:,1]>t)).sum()})
            for label,x in [("core",g[:,0]),("flank",g[:,2]),("core_minus_flank",g[:,0]-g[:,2])]:
                batch1,batch2=split_deltas(x)
                for m,ab in enumerate(MARKS):
                    cross.append({**head,"region":label,"mark":ab,
                        **genetic_concordance(np.round(batch1[:,m],7),np.round(batch2[:,m],7))})
                z=describe(group_means(x))
                boot=block_summary(z.reshape(len(rows),-1),chrom).reshape(-1,5,3)
                q=np.quantile(boot,[.025,.975],axis=0)
                for k,contrast in enumerate(CONTRASTS):
                    for j,mark in enumerate(MARKS):
                        out.append({**head,"region":label,"mark":mark,"effect":contrast,
                            "mean":z[:,k,j].mean(),"median":np.median(z[:,k,j]),"b_lo":q[0,k,j],"b_hi":q[1,k,j]})
                for ch in AUTO:
                    m=z[chrom==ch,1].mean(0)
                    bychr.append({**head,"region":label,"chrom":ch,"n_in_chr":(chrom==ch).sum(),**dict(zip(MARKS,m))})
                # Keep the two adult sexes in each batch balanced by swapping the two genotypes within each stratum.
                diffs=x[:,12:16].mean(0)-x[:,8:12].mean(0)
                perms=np.array(list(product([-1,1],repeat=4)))@diffs/4
                for k,r in enumerate(perms):
                    per.append({**head,"region":label,"permutation":k,"observed":k==15,**dict(zip(MARKS,r))})
                if label!="core_minus_flank":
                    mg=group_means(x).mean(0)
                    identity=symmetric(mg)
                    br=block_summary(x.reshape(len(x),-1),chrom).reshape(-1,16,3)
                    br=symmetric(group_means(br))
                    for key,val in identity.items():
                        lo,hi=np.quantile(br[key],[.025,.975])
                        shares.append({**head,"region":label,"component":key,"value":val,"b_lo":lo,"b_hi":hi})
                    for j,mark in enumerate(MARKS):
                        # The two genotype groups are not paired across age. Test the mutant beyond both control endpoints.
                        for wtidx,tag in [(range(4),"early_ctrl"),(range(8,12),"adult_ctrl")]:
                            vals=x.mean(axis=0)[:,j]
                            tt=stats.ttest_ind(vals[12:],vals[list(wtidx)],equal_var=False)
                            ci=tt.confidence_interval()
                            ages.append({**head,"region":label,"mark":mark,"ref":tag,"adult_mut":vals[12:].mean(),
                               "ref_mean":vals[list(wtidx)].mean(),"difference":vals[12:].mean()-vals[list(wtidx)].mean(),
                               "lo":ci.low,"hi":ci.high})
    for rows,name in [(out,"genome_uncertainty"),(signs,"locus_signs"),(per,"adult_sign_flips"),
                      (bychr,"by_chromosome"),(cross,"batch_concordance"),(shares,"composition"),(ages,"control_endpoints")]:
        df=pd.DataFrame(rows)
        write(df,DIR/(name+".tsv"))
        if name in ["composition","locus_signs"]:
            print(df.query("subset=='all' and group!='other'").round(4).to_string(index=False))
    return a,n,p,sums

if __name__=="__main__":
    decompose_profiles()
    genome_check()
