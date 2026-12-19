# investigations/tet_reference/code/technical.py
"""Separate technical contributors to the signed 5hmCG difference.
Use the identical loci for every within-row alternative. Never force an
estimate negative or positive when comparing genotype means.
"""
from direct import *
from spatial import BOOT
from raw_profiles import primary,gene_groups

def definitions():
    genes,_=primary()
    intervals=[]
    for name,use in gene_groups(genes):
        if name in ['long_both','long_neither','shared_active','Hox','DMV','shorter_both']:
            intervals.append(genes.loc[use,COLUMNS].assign(group=name))
    # Pre-existing low-modification references selected at P0 and P7 only.
    islands=read(OUT/'islands.tsv.gz').query('clean')[COLUMNS].copy()
    intervals.append(islands.assign(group='early_low_CGI'))
    e=read(O/'elements.tsv.gz')
    names=['pc_late','pc_early','pc_both','pc_late_p7_0','pc_late_p7_2','pc_late_p7_0_distal','gc_late_pc_late','frank_late_pc_late','frank_early','frank_late','atac_loss']
    groups=[]
    for name,sel in panels(e):
        if name in names:groups.append(e.loc[sel,['chrom','center']].assign(group=name))
    return pd.concat(intervals,ignore_index=True),pd.concat(groups,ignore_index=True)

def channels(c):
    # x, chemistry, [T,C] ordered tkOx tkBS WT1Ox WT1BS ...
    d=c.sum(-1)
    assert np.all(d>0)
    value=c[:,:,1]/d
    m=value[:,::2];s=value[:,1::2]
    out={}
    def add(key,data):
        out[key+'_m']=data[:,0]
        out[key+'_s']=data[:,1]
        out[key+'_h']=data[:,1]-data[:,0]
        out[key+'_clip']=np.maximum(out[key+'_h'],0)
        out[key+'_one']=data[:,1]*(1-data[:,0])
    add('tk',value[:,:2])
    if value.shape[1]==6:
        add('wt1',value[:,2:4]);add('wt2',value[:,4:6])
        # Equal average of WT fractions, before nonlinear restriction.
        add('mean',(value[:,2:4]+value[:,4:6])/2)
        out['mean_after_clip']=(out['wt1_clip']+out['wt2_clip'])/2
        wt=c[:,2:4]+c[:,4:6]
    else:
        wt=c[:,2:4]
    add('wt',wt[:,:,1]/wt.sum(-1))
    return out

def combine_channels(a,spec):
    if spec=='pooled':
        return np.concatenate([a[:,:,:2],a[:,:,2:4]+a[:,:,4:6]],axis=2)
    return a

def measure(p,pub,ev,values,layer,paired,available,technique):
    # pub: dyad, strand, time, observed species. Restrict to the original
    # matched profile study and require identical raw strata at each step.
    raw=combine_channels(values,available)
    if layer=='strand':
        same=np.isfinite(pub[:,:,:,0]).all(2)&(raw.sum(-1)>0).all(2)
        ok=same.any(1)
        valid=same[ok]
        c=raw[same]
        obs=pub[same]
        def average(x):
            z=np.zeros(valid.shape)
            z[valid]=x
            return z.sum(1)/valid.sum(1)
    else:
        c=raw.sum(1,dtype='i4')
        ok=(c.sum(-1)>0).all(1)
        c=c[ok]
        ss=np.isfinite(pub[ok,:,:,0]).all(2)
        obs=np.where(ss[:,:,None,None],pub[ok],0).sum(1)/ss.sum(1)[:,None,None]
        def average(x):return x
    n=len(c)
    if n==0:return None
    metrics=channels(c)
    if technique=='r1':
        non=combine_channels(paired,available)
        z=non[same] if layer=='strand' else non.sum(1,dtype='i4')[ok]
        nodup=channels(z)
        metrics.update({'repeated_'+k:v for k,v in nodup.items() if k.endswith(('_h','_clip'))})
    metrics.update(pub_wt=obs[:,2,1],pub_tk=obs[:,3,1],p7=obs[:,1,1],p0=obs[:,0,1],
                   pub_wt_m=obs[:,2,0],pub_tk_m=obs[:,3,0])
    metrics={k:average(v) for k,v in metrics.items()}
    metrics['ba_change_h']=ev[ok,12:,1].mean(1)/1000-ev[ok,8:12,1].mean(1)/1000
    # Raw molecular sums across matched positions to compare read weighting.
    for j,tag in enumerate(LABELS[:c.shape[1]]):
        for flag,v in [('n',c[:,j].sum(1)),('C',c[:,j,1])]:
            if layer=='strand':v=average(v)*valid.sum(1)
            metrics['reads_'+tag+'_'+flag]=v
    return p[ok],metrics

def aggregate_ranges(p,measures,genes,regions):
    # Build interval sums once per measure. Divide by exact site counts
    # later for equal-region means. No zero imputation of empty windows.
    g0=len(genes)
    windows=[genes]
    for half in [200,500,2000]:
        windows.append(regions.assign(start=regions.center-half,end=regions.center+half+1))
    q=pd.concat(windows,ignore_index=True)
    lo=np.searchsorted(p,q.start)
    hi=np.searchsorted(p,q.end)
    keys=list(measures)
    out=np.empty((len(q),len(keys)+1))
    out[:,0]=hi-lo
    for j,name in enumerate(keys,1):
        cs=np.r_[0.,np.cumsum(measures[name],dtype='f8')]
        out[:,j]=cs[hi]-cs[lo]
    t=len(regions)
    body,core,inner,outer=np.split(out,[g0,g0+t,g0+2*t])
    flank=outer-inner
    paired=(core[:,0]>0)&(flank[:,0]>0)
    keys=['n']+keys
    ans=[]
    for window,arr,rows in [('body',body,genes),('core',core,regions),('flank',flank,regions)]:
        use=arr[:,0]>0 if window=='body' else paired
        for weight in ['site','region']:
            scores=arr[use].copy()
            if weight=='region':
                scores[:,1:]/=scores[:,0,None]
            frame=pd.DataFrame(scores,columns=keys).assign(group=rows.group.to_numpy()[use],elements=1)
            summary=frame.groupby('group').sum().reset_index()
            summary['weight']=weight;summary['window']=window
            ans.append(summary)
    return pd.concat(ans,ignore_index=True)

def one(chrom,genes,regions,subset):
    p,x,ev=get_grid(chrom)
    g=genes[genes.chrom==chrom].copy()
    e=regions[regions.chrom==chrom]
    # Early CGI screen is independent of old and new adult genotype estimates.
    available=np.isfinite(x[:,:,:2,0]).all(2)
    y=np.where(available[:,:,None,None],x[:,:,:2],0).sum((1,3))
    live=available.any(1)
    y=y[live]/available[live].sum(1)[:,None]
    n,s=rangesum(p[live],y,g)
    low=(n>=20)&(s<=.10*n[:,None]).all(1)
    g=g[(g.group!='early_low_CGI')|low]
    common=np.isfinite(x[:,:,:,0]).all(2).any(1)&(ev[:,:,0]>=0).all(1)
    p=p[common];x=x[common];ev=ev[common]
    c=[]
    for i in subset:
        with np.load(K/'full'/ORDER[i]/f'{chrom}.npz') as counts:
            c.append([counts[k].reshape(-1,2,2)[common] for k in ['r1','r2','r1_allpaired']])
    m=np.stack(c,axis=-2)
    out=[]
    for mode,a in [('r1',m[0]),('r2',m[1]),('r1_or_r2',np.where(m[0].any(3,keepdims=True),m[0],m[1]))]:
        for layer in ['strand','dyad']:
            for spec in (['six','pooled'] if len(subset)==6 else ['single']):
                result=measure(p,x,ev,a,layer,m[2],spec,mode)
                if result is None: continue
                pos,measures=result
                out.append(aggregate_ranges(pos,measures,g,e).assign(chrom=chrom,mode=mode,layer=layer,support=spec))
                print(chrom,mode,layer,spec,len(pos),flush=True)
    return pd.concat(out,ignore_index=True)

def derive(d):
    d=d.set_index('chrom').reindex(AUTO,fill_value=0)
    weight=d[d.elements>0].weight.iat[0]
    # Read-weighted comparisons only meaningful from the original sums.
    cols=[k for k in d if k not in ['group','mode','layer','support','window','weight'] and d[k].notna().any()]
    draw=np.vstack([np.ones(19),BOOT])
    totals=pd.DataFrame(draw@d[cols].to_numpy(),columns=cols)
    den=totals.n if weight=='site' else totals.elements
    out=100*totals.div(den,axis=0)
    z={}
    for key in ['tk','wt']:
        for k in ['h','s','m','clip','one']:z[key+'_'+k]=out[key+'_'+k]
        z['pub_'+key]=out['pub_'+key]
        z['pub_'+key+'_m']=out['pub_'+key+'_m']
    for k in ['h','clip','one','m','s']:z['delta_'+k]=out['tk_'+k]-out['wt_'+k]
    z['delta_pub']=out.pub_tk-out.pub_wt
    z['delta_pub_m']=out.pub_tk_m-out.pub_wt_m
    z['delta_bap']=out.ba_change_h
    z['d_clip_minus_signed']=z['delta_clip']-z['delta_h']
    z['d_pub_minus_clip']=z['delta_pub']-z['delta_clip']
    z['d_pub_minus_signed']=z['delta_pub']-z['delta_h']
    if 'mean_h' in out:
        for tag in ['wt1','wt2','mean']:
            for k in ['m','s','h','clip']:z[tag+'_'+k]=out[tag+'_'+k]
        for k in ['h','clip']:
            for tag in ['wt1','wt2','mean']:z['delta_'+k+'_'+tag]=out['tk_'+k]-out[tag+'_'+k]
        z['delta_clip_after']=out.tk_clip-out.mean_after_clip
        z['wt2_minus_wt1_h']=out.wt2_h-out.wt1_h
    if 'repeated_tk_h' in out:
        z['delta_h_incl_duplicates']=out.repeated_tk_h-out.repeated_wt_h
        z['delta_clip_incl_duplicates']=out.repeated_tk_clip-out.repeated_wt_clip
    if weight=='site':
        def rate(token):
            prefixes=[token]
            if token.startswith('wt') and 'mean_h' in out:prefixes=[token,token.replace('1','2')]
            return 100*sum(totals[f'reads_{k}_C'] for k in prefixes)/sum(totals[f'reads_{k}_n'] for k in prefixes)
        z['read_weighted']=rate('tkBs')-rate('tkOx')-rate('wt1Bs')+rate('wt1Ox')
    return pd.DataFrame(z),totals.n.iat[0],totals.elements.iat[0],(d.elements>0).sum()

def summarize(d):
    rows=[]
    fields=['mode','support','layer','weight','group']
    for key,g in d.groupby(fields):
        vals={}
        for win,t in g.groupby('window'):
            vals[win]=derive(t)
        if 'core' in vals and 'flank' in vals:
            x,n,num,blocks=vals['core'];y,n2,num2,_=vals['flank']
            assert num==num2
            vals['spatial']=(x-y,min(n,n2),num,blocks)
        for win,(x,n,elem,blocks) in vals.items():
            if elem<15:continue
            limits=x.iloc[1:].quantile([.025,.975]) if blocks>=10 else None
            row=x.iloc[0]
            for name in x:
                rows.append(dict(**dict(zip(fields,key)),window=win,n=n,regions=elem,blocks=blocks,signal=name,estimate=row[name],
                                 lo=limits.at[.025,name] if limits is not None else np.nan,hi=limits.at[.975,name] if limits is not None else np.nan))
    return pd.DataFrame(rows)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--control',choices=['both','WT1','WT2'],default='both')
    ap.add_argument('--summarize-only',action='store_true')
    args=ap.parse_args()
    chosen={'both':list(range(6)),'WT1':[0,1,2,3],'WT2':[0,1,4,5]}[args.control]
    dest=O/f'technical_{args.control}_by_chrom.tsv.gz'
    if not args.summarize_only:
        genes,regions=definitions()
        d=pd.concat([one(chrom,genes,regions,chosen) for chrom in AUTO],ignore_index=True)
        write(d,dest)
    z=summarize(read(dest))
    write(z,O/f'technical_{args.control}.tsv.gz')
    print(z.query("mode=='r1_or_r2' and weight=='region' and group in ['pc_late','long_both'] and signal in ['delta_h','delta_clip','delta_pub','delta_h_mean','wt2_minus_wt1_h']").pivot(index=['layer','support','group','window','regions'],columns='signal',values='estimate').round(2).to_string())
