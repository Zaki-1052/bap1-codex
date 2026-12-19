# investigations/polycomb/code/laas_compare.py
"""Compare H3K36me3 across laboratories at silent and transcribed intervals matched by coordinate."""
from laas_windows import *
from specificity import values
from scipy.stats import spearmanr
from scipy.stats import t as tdist

def add_public(d,stage):
    x=read(TAB/'laas_manifest.tsv')
    if stage=='P21':x=x[x.age.eq('P21')&x.mark.eq('H3K36me3')]
    if stage=='both':x=x[x.mark.eq('H3K36me3')]
    x=x.copy()
    d=add_tracks(d,x.gsm)
    profiles={}
    for (age,mark),p in x.groupby(['age','mark']):
        group=p.set_index('role')
        profiles[(age,mark,'IP')]=d[[group.loc['IP','gsm']]].to_numpy()
        profiles[(age,mark,'input')]=d[[group.loc['input','gsm']]].to_numpy()
    y=read(TAB/'matlik_pairs.tsv')
    for age in ['P7','P21']:
        r=y[y.stage.eq(age)].sort_values('rep')
        assert len(r)==5
        # R1 and R2 share an input. Keep four distinct input tracks when forming the combined signal.
        profiles[(age,'H3K27me3','IP')]=d[r.ip].to_numpy()
        profiles[(age,'H3K27me3','input')]=d[r.input_gsm.drop_duplicates()].to_numpy()
    for gt in ['ctrl','mut']:
        for target,mark in [('me3','H3K27me3'),('k36me3','H3K36me3'),('k36me2','H3K36me2'),('ac','H3K27ac'),('ub','H2AK119ub'),('ring','Ring1B')]:
            profiles[(gt,mark,'CUT')]=values(d,target,gt)
    return d,profiles

def groups(d,signals):
    quiet=d.quiet.to_numpy()
    late=signals[('ctrl','H3K27me3','CUT')][:,:2].mean(axis=1)
    p21=signals[('P21','H3K27me3','IP')][:,:2].mean(axis=1)
    matched=quiet&(late>np.quantile(late[quiet],.75))&(p21>np.quantile(p21[quiet],.75))
    tags={'quiet':quiet,
          'wt_high':quiet&(late>=np.quantile(late[quiet],.90)),
          'wt_low':quiet&(late<=np.quantile(late[quiet],.10)),
          'p21_high':quiet&(p21>=np.quantile(p21[quiet],.90)),
          'p21_low':quiet&(p21<=np.quantile(p21[quiet],.10)),
          'both_upper_quartile':matched,
          'expressed_5':d.active5prime.to_numpy(),
          'expressed_3':d.active3prime.to_numpy()}
    subset=group_sites()[['landmark','tag']]
    for k in ['both','new_only','ring_only','other']:
        keep=subset.loc[subset.tag.eq(k),'landmark']
        tags[k]=d.landmark.isin(keep).to_numpy()&d.clean.to_numpy()
    return tags

def ci(x):
    s=len(x)
    if s==1:return [np.nan,np.nan]
    half=tdist.ppf(.975,s-1)*x.std(ddof=1)/np.sqrt(s)
    return [x.mean()-half,x.mean()+half]

def totals(score,keep,chrom):
    ids=chrom[keep]
    n=np.bincount(ids,minlength=19).astype(float)
    aggregate=np.column_stack([np.bincount(ids,weights=score[keep,j],minlength=19) for j in range(score.shape[1])])
    return n,aggregate

def ratios(d,signals,tags):
    # Ratios are first calculated within library to remove global scales. Site weights are equal.
    base=tags['expressed_3']
    chrom=np.array([int(c[3:])-1 for c in d.chrom])
    assert set(chrom)==set(range(19))
    rng=np.random.default_rng(971305)
    sampled=rng.multinomial(19,np.full(19,1/19),size=5000)
    rows=[];indiv=[];store={}
    for key,score in signals.items():
        cohort,mark,mode=key
        n,all_ref=totals(score,base,chrom)
        ref=all_ref.sum(axis=0)/n.sum()
        assert (ref>0).all()
        for label,keep in tags.items():
            k,all_group=totals(score,keep,chrom)
            v=all_group.sum(axis=0)/k.sum()
            ratio=v/ref
            lower,upper=ci(ratio)
            ok=(sampled@k>0)&(sampled@n>0)
            w=sampled[ok]
            boot=(w@all_group)/(w@k)[:,None]/((w@all_ref)/(w@n)[:,None])
            assert np.isfinite(boot).all()
            a,b=np.quantile(boot.mean(axis=1),[.025,.975])
            store[key+(label,)]=(ratio.mean(),boot.mean(axis=1),ok)
            rows.append([cohort,mark,mode,label,keep.sum(),(k>0).sum(),int(n.sum()),score.shape[1],v.mean(),ref.mean(),ratio.mean(),ratio.min(),ratio.max(),lower,upper,a,b])
            indiv.extend([[cohort,mark,mode,label,i+1,k.sum(),x,r,t] for i,(x,r,t) in enumerate(zip(v,ref,ratio))])
    agg=pd.DataFrame(rows,columns=['cohort','mark','assay','group','n','n_chr','n_ref','n_libraries','group_mean','ref_mean','ratio','min','max','sample_low','sample_high','chrom_low','chrom_high'])
    single=pd.DataFrame(indiv,columns=['cohort','mark','assay','group','index','n','group_mean','ref_mean','ratio'])
    controls=[]
    for key,x in store.items():
        age,mark,mode,label=key
        if mode!='IP':continue
        c=store[(age,mark,'input',label)]
        assert np.array_equal(x[2],c[2])
        ratio=x[0]/c[0]
        low,high=np.quantile(x[1]/c[1],[.025,.975])
        controls.append([age,mark,label,x[0],c[0],ratio,low,high])
    ctrl=pd.DataFrame(controls,columns=['cohort','mark','group','IP','input','relative','chrom_low','chrom_high'])
    return agg,single,ctrl

def regional(d,sig,tags):
    # Compare within the RNA-poor regions for H3K27me3 and H3K36me3. Aggregate numerator and input separately.
    q=tags['quiet']
    src={};out=[]
    for (age,mark,mode),values in sig.items():
        z=values.mean(axis=1)
        src[f'{age}_{mark}_{mode}']=z
        if mode=='IP':
            v=sig[(age,mark,'input')].mean(axis=1)
            src[f'{age}_{mark}_adj']=np.log2((z+.25)/(v+.25))
    for k,x in src.items():
        if 'H3K36me3' not in k:continue
        for j,y in src.items():
            if 'H3K27me3' not in j:continue
            # Use the full set of quiet windows, not the jointly selected upper quartile.
            out.append([k,j,q.sum(),spearmanr(x[q],y[q]).statistic])
    z=pd.DataFrame(out,columns=['K36_track','K27_track','n','rho'])
    data=pd.concat([d[['chrom','start','end','landmark','part','n_read_max','ensembl','name','P7_Math1','P7_Neurod1','P21_Neurod1']],
                    pd.DataFrame(src),pd.DataFrame(tags)],axis=1)
    assert data.columns.is_unique
    checks=[]
    for k in ['wt_high','wt_low','p21_high','p21_low','both_upper_quartile']:
        take=tags[k]
        for key in [('ctrl','H3K27me3','CUT'),('P21','H3K27me3','IP')]:
            y=sig[key][:,2:]
            checks.append([k,key[0],take.sum(),y[take].mean(),y[tags['expressed_3']].mean(),(y[take].mean(axis=0)/y[tags['expressed_3']].mean(axis=0)).mean()])
    check=pd.DataFrame(checks,columns=['group','cohort','n','mean_me3','active_me3','held_ratio'])
    return data,z,check
def main(stage):
    d=pd.read_parquet(FOLDER/'public_windows.parquet',use_threads=False)
    d,sig=add_public(d,stage)
    tag=groups(d,sig)
    a,b,c=ratios(d,sig,tag)
    e,f,g=regional(d,sig,tag)
    for label,t in [('ratios',a),('libraries',b),('control',c),('regions',e),('rho',f),('validation',g)]:
        write(t,TAB/f'laas_{stage}_{label}.tsv.gz')
    print(a[(a.mark=='H3K36me3')&(a.assay!='input')&a.group.isin(['quiet','wt_high','wt_low','both_upper_quartile','expressed_5'])].round(3).to_string(index=False))
    print(c[(c.mark=='H3K36me3')&c.group.isin(['quiet','wt_high','wt_low','both_upper_quartile','expressed_5'])].round(3).to_string(index=False))
    print(g.round(3).to_string(index=False))
    print(f[f.K36_track.str.contains('CUT|adj')&f.K27_track.str.contains('CUT|adj')].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['P21','both','all'])
    main(p.parse_args().stage)
