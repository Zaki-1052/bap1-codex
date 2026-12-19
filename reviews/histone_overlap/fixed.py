# reviews/histone_overlap/fixed.py
"""Use actual tested intervals as the background and report both orientations of each comparison."""
from source_check import *
from scipy.stats import spearmanr
import scipy

DPA=DIR/'DPA'
CONS=DIR/'Func_annotation_v2/subtracted_bedfiles/consensus'
def only(base,glob):
    path,=base.glob(glob)
    return path
inputs={'Dev':only(DPA,'Milo/261012_Milo_K119ub_ctrl_dev_diffbind/*results_ap.txt'),
        'GenoEarly':only(DPA,'early/250823_Bap1_early_K119ub/*results_ap.txt'),
        **{name:REPOS/'mariner_hi-c/peaks/diffbind'/(prefix+'_diffbind_results_summit_appended_ap.txt')
           for name,prefix in [('GenoLate','K119ub'),('K27ac','K27ac'),('K27me3','K27me3'),('ATAC','ATAC_allATAC')]}}
sign=['up','dn']
queries={'adult':['GenoLate','K27ac','K27me3','ATAC'],'development':['Dev','GenoEarly','GenoLate']}
seed=4248
boot=np.random.default_rng(seed).multinomial(19,np.full(19,1/19),size=10000)
rename={'GenoLate':'K119ub'}
def input_table(key):
    p=pd.read_table(source(inputs[key]))
    p=p[p.Peak_Chr.isin(AUTO)].copy()
    p['row']=p.index+1
    p=p.reset_index(drop=True)
    p[POS]=p[['Peak_Chr','Peak_Start','Peak_End']]
    assert p[['start','end','Fold','FDR']].notna().all().all()
    assert (p.end-p.start+1==p.width).all() and not p.duplicated(POS).any()
    p['label']=np.select([(p.FDR<.05)&(p.Fold>0),(p.FDR<.05)&(p.Fold<0)],sign,default='other')
    p['dc']=p.Conc_late-p.Conc_early if key=='Dev' else p.Conc_mut-p.Conc_ctrl
    assert ((p.FDR>=.05)|(p.Fold*p.dc>0)).all()
    p['valid']=p.Summit_Chr.eq(p.chrom)&p.Summit_Start.le(p.end)&p.Summit_End.ge(p.start)&(p.Summit_End-p.Summit_Start).eq(400)
    print(key,'autosomal',len(p),'valid summits',p.valid.sum(),'significant count and concentration signs',
          p.label.value_counts().to_dict(),'rho',spearmanr(p.dc,p.Fold).statistic)
    return p
def geometry(p,mode):
    z=p.copy()
    legacy=mode.startswith('legacy')
    z.start-=int(not legacy)
    if mode in ['cap','legacy_cap']:
        bound=(p.Summit_Start>=p.start)&(p.Summit_End<=p.end)&p.valid
        s=np.where(bound,(p.Summit_Start+p.Summit_End)//2-int(not legacy),(z.start+z.end)//2)
        broad=(z.end-z.start)>10000
        z.loc[broad,'start']=s[broad]-5000
        z.loc[broad,'end']=s[broad]+5000
    elif mode=='summit':
        z=z[z.valid].copy()
        z['start']=z.Summit_Start-1
        z['end']=z.Summit_End
    else:assert mode in ['full','legacy_full']
    z[['start','end']]=z[['start','end']].astype(np.int64)
    z=clean(z)
    assert z.end.gt(z.start).all()
    return z
def original_rows(x):
    stats=[]
    for series,labels in queries.items():
        for name in labels:
            u=x[name]
            if series=='development':
                allrows=intervals(AGE/'universes'/('U_'+name+'.bed'))
                assert keys(allrows)<=keys(u)
                missing=~pd.MultiIndex.from_frame(u[POS]).isin(pd.MultiIndex.from_frame(allrows))
                assert (missing==u.Summit_Chr.isna()).all() if name!='Dev' else not missing.any()
            used=geometry(u,'legacy_full' if series=='development' else 'legacy_cap')
            for direction in sign:
                if series=='adult':
                    fname=rename.get(name,name)+('_up' if direction=='up' else '_down')
                    file=HM/'beds'/(fname+'.bed')
                else:
                    file=AGE/'beds'/(name+'_'+direction+'.bed')
                b=clean(intervals(file))
                a=used[used.label.eq(direction)]
                assert len(b)==len(keys(b)) and keys(b)<=keys(a),(series,name,direction,len(keys(b)-keys(a)))
                stats.append(dict(series=series,assay=name,direction=direction,staged_n=len(b),matched=len(keys(b)&keys(a)),
                             from_tested=len(a),n_extra=len(keys(a)-keys(b))))
    return pd.DataFrame(stats)

def total(u):
    return u.groupby('chrom').sum(numeric_only=True).reindex(AUTO,fill_value=0).to_numpy(float)

def metric(t):
    a,n,c,m=t.T
    return np.log2((a+.5)*(m-c+.5)/((n-a+.5)*(c+.5)))
def calculate(x,a,b,adjust=True):
    # q against remaining tested intervals. Resample full chromosomes jointly for both rows.
    tab=total(x[['chrom']].assign(case=a*1,hit=(a&b)*1,other=(~a)*1,rest=(~a&b)*1))[:,[1,0,3,2]]
    y=tab.sum(axis=0); hits,n,others,m=map(int,y)
    assert n and m
    low,high=np.quantile(metric(boot@tab),[.025,.975])
    subset=dict(hits=hits,n=n,ref_hits=others,ref_n=m,pct=100*hits/n,ref_pct=100*others/m,
                log2OR=metric(y),low=low,high=high)
    # Do not estimate width-adjusted effects on the 71 dual-mark regions.
    if not adjust:
        print('sparse dual-mark group, retain only counts and percentages',len(x),n,m)
        return {k:v for k,v in subset.items() if k not in ['log2OR','low','high']}
    # Standardize the reference hit fraction to the chromosome/length distribution of the query.
    g=x[['chrom']].assign(width=x.end-x.start,a=a*1,m=(~a)*1,h=(a&b)*1,r=(~a&b)*1)
    g['bin']=g.groupby('chrom').width.transform(lambda z:pd.qcut(z,q=10,labels=False,duplicates='drop') if z.nunique()>1 else 0)
    c=g.groupby(['chrom','bin'],as_index=False)[['a','m','h','r']].sum()
    c=c[c.a.gt(0)&c.m.gt(0)].copy()
    c['expected']=c.r*c.a/c.m
    v=total(c[['chrom','a','h','expected']]); mt,mh,me=v.sum(axis=0)
    assert mt>0
    diff=100*(mh-me)/mt
    nums=boot@v
    assert (nums[:,0]>0).all()
    l,h=np.quantile(100*(nums[:,1]-nums[:,2])/nums[:,0],[.025,.975])
    return dict(hits=hits,n=n,ref_hits=others,ref_n=m,pct=100*hits/n,ref_pct=100*others/m,
                log2OR=metric(y),low=low,high=high,matched_n=int(mt),matched_hits=int(mh),matched_expected=me,
                matched_difference_pp=diff,matched_low=l,matched_high=h)

def direct(x,a,b,c):
    # Difference in rates of two target labels in the SAME query group. Both labels can overlap one broad query.
    v=total(x[['chrom']].assign(n=a*1,up=(a&b)*1,dn=(a&c)*1,both=(a&b&c)*1))
    n,up,dn,both=map(int,v.sum(axis=0))
    r=boot@v
    assert n>0
    p=np.divide(100*(r[:,1]-r[:,2]),r[:,0],out=np.full(len(r),np.nan),where=r[:,0]>0)
    assert np.isfinite(p).mean()>.99
    low,high=np.nanquantile(p,[.025,.975])
    return dict(n=n,up=up,dn=dn,both=both,up_pct=100*up/n,dn_pct=100*dn/n,difference_pp=100*(up-dn)/n,lo=low,hi=high)

def links(x,y):
    # A reciprocal best overlap is chosen without considering any differential labels.
    b=bf.overlap(x[POS],y[POS],how='inner',return_index=True,return_overlap=True)
    b['bp']=b.overlap_end-b.overlap_start
    best1=b.sort_values(['index','bp','start_','end_','index_'],ascending=[True,False,True,True,True]).drop_duplicates('index')
    best2=b.sort_values(['index_','bp','start','end','index'],ascending=[True,False,True,True,True]).drop_duplicates('index_')
    best=best1[best1.index.isin(best2.index)]
    assert best['index'].is_unique and best.index_.is_unique
    return best['index'].to_numpy(int),best.index_.to_numpy(int)

def evaluate(out):
    print(sys.version,np.__version__,pd.__version__,scipy.__version__,bf.__version__,'seed',seed)
    out.mkdir(exist_ok=False)
    tables={key:input_table(key) for key in inputs}
    original=original_rows(tables)
    print(original.to_string(index=False));original.to_csv(out/'labels.tsv',sep='\t',index=False)
    rows=[];diff=[];fold=[];perpeak=[];ctx=[];pairtables=[]
    for series,names in queries.items():
        primary='cap' if series=='adult' else 'full'
        for mode in dict.fromkeys([primary,'full','summit']):
            frames={key:geometry(tables[key],mode) for key in names}
            for one,two in itertools.combinations(names,2):
                first,second=frames[one],frames[two]
                i,j=links(first,second)
                for name,target,x,y,ii,jj in [(one,two,first,second,i,j),(two,one,second,first,j,i)]:
                    key=dict(series=series,geometry=mode,query=name,target=target)
                    flags={label:counts(x,y[y.label.eq(label)]) for label in ['up','dn','other']}
                    eligible=sum(flags.values())>0
                    best=np.full(len(x),-1)
                    best[ii]=jj
                    assert eligible[ii].all()
                    if mode==primary:
                        data=x[POS+['row','label','Fold','FDR']].assign(**key,**flags,measured=eligible,paired=best>=0)
                        for col in ['row','label','Fold','FDR']:
                            data['partner_'+col]=y[col].reindex(best).to_numpy()
                        perpeak.append(data)
                    # Keep label assignment independent of the target response.
                    for pop,ix in [('all',np.arange(len(x))),('target',np.where(eligible)[0]),('reciprocal',ii)]:
                        if mode!=primary and pop=='target': continue
                        u=x.iloc[ix].reset_index(drop=True)
                        up,dn=[(flags[label][ix]>0) if pop!='reciprocal' else y.label.iloc[jj].eq(label).to_numpy() for label in sign]
                        for a in sign:
                            q=u.label.eq(a).to_numpy()
                            diff.append(dict(**key,population=pop,direction=a,**direct(u,q,up,dn)))
                            for b,v in zip(sign,[up,dn]):
                                rows.append(dict(**key,population=pop,direction=a,response=b,**calculate(u,q,v)))
                        if pop=='reciprocal':
                            partner=y.iloc[jj].reset_index(drop=True)
                            for a in ['up','dn','other']:
                                v=partner[u.label.eq(a)]
                                lo,hi=v.Fold.quantile([.25,.75])
                                fold.append(dict(**key,direction=a,n=len(v),median=v.Fold.median(),q25=lo,q75=hi,
                                                 pos=sum(v.Fold>0),neg=sum(v.Fold<0),sig_up=sum(v.label=='up'),sig_dn=sum(v.label=='dn')))
                        if mode==primary and pop=='all' and name=='Dev':
                            ac=counts(u,intervals(CONS/'Epi/K27ac_ctrl.bed'))>0
                            me=counts(u,intervals(CONS/'Epi/K27me3_ctrl.bed'))>0
                            for group,idx in [('ac_only',ac&~me),('me3_only',me&~ac),('both',me&ac),('neither',~me&~ac)]:
                                for a,v in zip(sign,[up,dn]):
                                    ctx.append(dict(**key,context=group,direction=a,**calculate(u[idx],u.label.eq(a).to_numpy()[idx],v[idx],adjust=group!="both")))
            print('finished',series,mode)
    for name,data in [('effects',rows),('paired_difference',diff),('continuous',fold),('context',ctx)]:
        d=pd.DataFrame(data)
        check=d.loc[d.context!='both'] if name=='context' else d
        assert np.isfinite(check.select_dtypes('number')).all().all(),name
        if name=='context':
            both=d[d.context=='both']
            assert both[['log2OR','low','high','matched_n']].isna().all().all() and (both.n+both.ref_n==71).all()
            d['status']=np.where(d.context.eq('both'),'counts_only','estimated')
        d.to_csv(out/(name+'.tsv'),sep='\t',index=False)
    z=pd.concat(perpeak,ignore_index=True)
    assert not z.duplicated(['series','query','target','row']).any()
    z.to_csv(out/'membership.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    manifest(out/'inputs.tsv')
    print('PASS')
if __name__=='__main__':evaluate(Path(sys.argv[1]))
