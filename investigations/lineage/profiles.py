# investigations/lineage/profiles.py
"""Age and differentiation contrasts using cell-state markers learned outside the mutant study."""
from anchors import *
from measure import ecolumns,cgrates
from scipy.stats import rankdata
import sys
sys.path.insert(0,str(R/'investigations/development/code'))
from external_contrasts import test,compare,PRIMARY as TRACKS

META=qc_samples()
SIGNAL=TRACKS.track.to_list()
STAGE_LABEL={'early':'early','P12':'P12','P13':'P13','adult':'adult'}
ZONES=["core","flank","core_minus_flank"]
COUNTS=['mc','hmc','sum']
GCP,GCD7,GCM7,GCD14,GCM14,GCM63=PRIMARY
CONTROLS=['astro_Bergmann','Oligodendrocyte','Microglia','Interneuron_late','PC','UBC_diff','OPC','Vascular']
RATIOS=[(GCM63,GCM14),(GCM14,GCD14),(GCM63,GCD14),(GCM63,GCP),
        (GCM7,GCP),(GCD7,GCP),(GCM7,GCD7),(GCM14,GCM7),(GCM63,GCM7),
        (GCD14,GCD7),(GCM14,GCP),(GCD14,GCP),(GCM63,GCD7)]
RATIOS += [(v,c) for v in [GCM63,GCM14,GCP] for c in CONTROLS]

def inputs(w,cols=None):
    return pd.read_parquet(OUTPUT/(w+".parquet"),columns=cols,use_threads=False)

def sets(x):
    base=x.primary
    choices={
       'primary':base,
       'all_clean':x.clean,
       'apart_from_frank':base&x.separate_frank,
       'no_frank_peak':base&x.no_frank_peak,
       'no_ctcf':base&~x.external_ctcf,
       'intergenic':base&x.annotation.eq("Intergenic"),
       'intronic':base&x.annotation.eq("Intronic"),
       'no_chr6_8':base&~x.chrom.isin(['chr6','chr8'])}
    for tag,mask in choices.items():
        refs={}
        for name in LINEAGE+CONTROLS:
            filt=mask&x.ref_type.eq(name)
            if filt.sum()>=50:refs[name]=np.flatnonzero(filt)
        yield tag,refs

def assay_test(series,kind):
    # One contrast per library. The genome determines the locations; libraries estimate heterogeneity.
    if kind=="signal":
        for mark,g in TRACKS.groupby("mark",sort=False):
            phases={}
            for age,q in g.groupby('stage'):
                phases[age]=test(series[q.index],q.condition.eq("mut"),q.batch)
                yield mark,age,phases[age]
            for age in phases:
                if age!='adult' and 'adult' in phases:
                    yield mark,'adult_minus_'+age,compare(phases,age,'adult')
    else:
        result={}
        for age,g in META.groupby('stage'):
            strata=g.sex+'_'+g.batch.astype(str)
            result[age]=test(series[g.index],g.condition.eq('mutant'),strata)
            yield kind,age,result[age]
        yield kind,'adult_minus_P12',compare(result,'P12','adult')

def chromatin():
    x=inputs('anchors')
    s=inputs('near',SIGNAL+['index_anchor'])
    assert np.array_equal(s.index_anchor,x.index)
    y=s[SIGNAL].to_numpy(dtype=float)
    ranks=np.column_stack([rankdata(z)*100/len(z) for z in y.T])
    u=inputs('local',SIGNAL).to_numpy(dtype=float)
    v=inputs('regional',SIGNAL).to_numpy(dtype=float)
    background=(v*20001-u*4001)/16000
    assert background.min()>-1.e-5
    rows=[];effects=[]
    for subset,refs in sets(x):
        ref=np.flatnonzero(x.primary)
        means={}
        for name,ix in [*refs.items(),("all_distal",ref)]:
            mu=y[ix].mean(axis=0)
            flank=background[ix].mean(axis=0)
            score=ranks[ix].mean(axis=0)
            assert (mu>0).all() and (flank>0).all()
            means[name]=(mu,flank,score)
            rows.append(pd.DataFrame(dict(subset=subset,ref_type=name,n=len(ix),track=SIGNAL,
                                      mean=mu,distal_background=flank,rank=score)))
        for num,den in RATIOS+[(name,"all_distal") for name in refs]:
            if num not in means or den not in means:continue
            a,b,c=means[num]
            d,e,f=means[den]
            for method,values in [('ratio',np.log2(a/d)),('rank',c-f),('local_enrichment',np.log2((a/b)/(d/e)))]:
                if method!='ratio' and subset not in ["primary","apart_from_frank"]:continue
                head=dict(subset=subset,numerator=num,denominator=den,n1=len(refs[num]),
                        n0=len(refs[den]) if den!='all_distal' else len(ref),method=method)
                for mark,age,statistics in assay_test(values,"signal"):
                    effects.append(dict(**head,mark=mark,age=age,**statistics))
        print("histone",subset,len(effects),flush=True)
    d=pd.concat(rows,ignore_index=True).merge(TRACKS[['track','stage','condition','batch','mark']],on="track",validate="many_to_one")
    write(d,OUTL/"chromatin_libraries.tsv.gz",float_format="%.10g")
    result=pd.DataFrame(effects)
    write(result,OUTL/"chromatin_effects.tsv.gz",float_format="%.10g")
    selected=result.query("subset=='primary' and method=='ratio' and denominator=='all_distal' and mark in ['ac','ub','atac','me3','zub','zac','z']")
    print(selected.pivot(index='numerator',columns=['mark','age'],values='delta').round(3).to_string())
    p=result.query("subset=='primary' and method=='ratio' and denominator in @PRIMARY and mark=='ac'")
    print(p[['numerator','denominator','age','n1','n0','wt','mut','delta','lo','hi','p_perm']].round(3).to_string(index=False))

def DNA():
    x=inputs('anchors')
    q={}
    for w in ['core','near','local']:
        a=inputs(w,['index_anchor','ncg']+ecolumns())
        assert np.array_equal(a.index_anchor,x.index)
        n=a.ncg.to_numpy()
        total=np.nan_to_num(cgrates(a))*n[:,None,None]*1000
        assert np.max(abs(total-np.rint(total)))<.2
        q[w]=(n,np.rint(total))
    core,cs=q['core'];n0,s0=q['near'];n1,s1=q['local']
    flank=n1-n0;fs=s1-s0
    assert (flank>=0).all() and fs.min()>=0
    good=(core>0)&(flank>0)
    values=[]
    for n,counts in [(core,cs),(flank,fs)]:
        a=counts/np.where(n>0,n,np.nan)[:,None,None]/10
        values.append(np.concatenate([a,a.sum(axis=2,keepdims=True)],axis=2))
    y=np.stack([*values,values[0]-values[1]],axis=1)
    assert np.isfinite(y[good]).all()
    records=[];estimates=[]
    for subset,refs in sets(x):
        ok={nm:idx[good[idx]] for nm,idx in refs.items() if good[idx].sum()>=30}
        means={}
        for nm,idx in ok.items():
            means[nm]=y[idx].mean(axis=0)
            val=means[nm]
            for z,zone in enumerate(ZONES):
                v=pd.DataFrame(val[z],columns=COUNTS)
                v["sample_id"]=META.sample_id
                v=v.assign(subset=subset,ref_type=nm,n=len(idx),n_source=len(refs[nm]),zone=zone,
                    ncg_core=int(core[idx].sum()),ncg_flank=int(flank[idx].sum()))
                records.append(v)
        for a,b in [(nm,None) for nm in ok]+RATIOS:
            if a not in means or (b is not None and b not in means):continue
            val=means[a] if b is None else means[a]-means[b]
            for iz,zone in enumerate(ZONES):
                head=dict(subset=subset,zone=zone,first=a,second=b if b else "none",n1=len(ok[a]),n0=0 if b is None else len(ok[b]))
                for im,mark in enumerate(COUNTS):
                    for term,age,statistics in assay_test(val[iz,:,im],mark):
                        estimates.append(dict(**head,mark=term,age=age,**statistics))
    records=pd.concat(records,ignore_index=True).merge(META[['sample_id','condition','stage','sex','batch']],on="sample_id",validate="many_to_one")
    write(records,OUTL/"evoc_libraries.tsv.gz",float_format="%.10g")
    stats=pd.DataFrame(estimates)
    write(stats,OUTL/"evoc_effects.tsv.gz",float_format="%.10g")
    q=stats.query("second=='none' and subset=='primary' and age=='adult'")
    print(q.pivot(index='first',columns=['mark','zone'],values='delta').round(3).to_string())
    print(stats.query("subset=='primary' and age=='adult' and mark=='hmc' and zone=='core_minus_flank' and second in @PRIMARY")[[
       'first','second','n1','n0','wt','mut','delta','lo','hi']].round(3).to_string(index=False))

if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument('--stage',choices=['chromatin','DNA'],required=True)
    args=a.parse_args()
    if args.stage=="chromatin":chromatin()
    else:DNA()
