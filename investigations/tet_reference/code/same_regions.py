# investigations/tet_reference/code/same_regions.py
"""Reconcile raw calls, published PC MLEs and lab pools on matched elements."""
from direct import *
from spatial import BOOT
from scipy.stats import spearmanr

def inputs(chrom,q,which):
    p,x,v=get_grid(chrom)
    ss=np.isfinite(x[:,:,:,0]).all(2)
    ok=ss.any(1)&(v[:,:,0]>=0).all(1)
    x=np.where(ss[ok,:,None,None],x[ok],0).sum(1,dtype='f8')/ss[ok].sum(1)[:,None,None]
    lab=v[ok].reshape(-1,4,4,2).mean(2)/1000
    labels=['p0','p7','wt','tk','eC','eK','aC','aK']
    base=np.concatenate([x,lab],axis=1)
    profiles={}
    for i,name in enumerate(labels):
        profiles[name+'_m']=base[:,i,0]
        profiles[name+'_h']=base[:,i,1]
    pos=p[ok]
    del p,x,v,lab
    data=[]
    for j in which:
        with np.load(K/'full'/ORDER[j]/f'{chrom}.npz') as f:
            aa=[f[t].reshape(-1,2,2)[ok] for t in ['r1','r2']]
            data.append(aa)
    counts=np.stack(data,axis=-2)
    assert counts.shape==(2,len(pos),2,len(which),2)
    records=[]
    for mode,mat in [('r1',counts[0]),('r2',counts[1]),('r1_or_r2',np.where(counts[0].any(3,keepdims=True),counts[0],counts[1]))]:
        a=mat.sum(axis=1,dtype='i4')
        z=a.sum(2)
        good=(z>0).all(1)
        if len(which)==4:cases=[('matched4',a,good)]
        else:
            cases=[('matched6',a,good),('pooled',np.concatenate([a[:,:2],a[:,2:4]+a[:,4:6]],axis=1),
                    (z[:,:2]>0).all(1)&((z[:,2:4]+z[:,4:6])>0).all(1))]
        for case,raw,mask in cases:
            b=raw[mask]
            val=b[:,:,1]/b.sum(2)
            m=val[:,::2];s=val[:,1::2];h=s-m
            cols={k:v[mask] for k,v in profiles.items()}
            for mark,w in [('m',m),('s',s),('h',h),('clip',np.maximum(h,0))]:
                cols['obsTK_'+mark]=w[:,0]
                cols['obsWT_'+mark]=w[:,1:].mean(axis=1)
            x=aggregate(pos[mask],np.column_stack(list(cols.values())),q,list(cols))
            records.append(x[x.n>0].assign(mode=mode,support=case,chrom=chrom))
    print(chrom,len(pos),[len(x) for x in records],flush=True)
    return pd.concat(records,ignore_index=True)

def summaries(d):
    groups=read(O/'elements.tsv.gz')
    g,_=primary()
    wp=read(O/'raw_gene_pairs.tsv')
    genes=dict(gene_groups(g))
    for tag in ['weak_loss','strong_loss']:
        genes[tag]=g.name.isin(wp.loc[wp['tail']==tag,'name'])&g.segment.eq('body')
    selected=['pc_late','pc_early','pc_both','pc_late_p7_0','pc_late_p7_2','frank_early','frank_late','gc_early','gc_late','atac_loss','atac_gain','gc_late_pc_late','frank_late_pc_late','frank_early_pc_late','frank_late_pc_early']
    panels1={tag:m for tag,m in panels(groups) if tag in selected}
    genes={tag:m for tag,m in genes.items() if tag in ['long','long_both','long_neither','shorter_both','DMV','Brd','Etv','weak_loss','strong_loss']}
    out=[];associations=[]
    for (mode,support),a in d.groupby(['mode','support']):
        x=a.copy()
        for k in ['m','h','s','clip']:x['raw_'+k]=x['obsTK_'+k]-x['obsWT_'+k]
        x['raw_clip_bias']=x.raw_clip-x.raw_h
        for k in ['m','h']:
            x['pub_'+k]=x['tk_'+k]-x['wt_'+k]
            x['ba_'+k]=x['aK_'+k]-x['aC_'+k]
            x['dev_'+k]=x['wt_'+k]-x['p7_'+k]
            x['baDev_'+k]=x['aC_'+k]-x['eC_'+k]
        x['published_minus_signed']=x.pub_h-x.raw_h
        terms=['raw_m','raw_h','raw_s','raw_clip','raw_clip_bias','pub_h','pub_m','ba_h','ba_m','dev_h','dev_m','baDev_h','baDev_m','published_minus_signed']
        scores={}
        for panel,meta in [(panels1,groups),(genes,g)]:
            gene=panel is genes
            part=x[x.window=='gene'].set_index('id') if gene else x[x.window=='core'].set_index('id')
            flank=x[x.window=='flank'].set_index('id')
            for name,mask in panel.items():
                ids=part.index.intersection(mask.index[mask])
                if not gene:ids=ids.intersection(flank.index)
                if len(ids)<15:continue
                y=part.loc[ids]
                if gene:
                    for cut in [1,10,25]:
                        z=y[y.n>=cut]
                        if len(z)<25:continue
                        for m in ['h','m']:
                            associations.append(dict(mode=mode,support=support,group=name,minimum=cut,n=len(z),mark=m,rho_raw_lab=spearmanr(z['raw_'+m],z['ba_'+m]).statistic,rho_raw_pub=spearmanr(z['raw_'+m],z['pub_'+m]).statistic,rho_pub_lab=spearmanr(z['pub_'+m],z['ba_'+m]).statistic))
                vals={'gene' if gene else 'core':y[terms]}
                if not gene:
                    vals['flank']=flank.loc[ids,terms]
                    vals['spatial']=vals['core']-vals['flank']
                for window,b in vals.items():
                    n=b.groupby(y.chrom).size().reindex(AUTO,fill_value=0).to_numpy()
                    total=b.groupby(y.chrom).sum().reindex(AUTO,fill_value=0).to_numpy()
                    assert np.isfinite(b.to_numpy()).all()
                    draws=np.vstack([np.ones(19),BOOT])
                    den=draws@n
                    samples=draws@total/np.where(den>0,den,np.nan)[:,None]
                    scores[name,window]=samples
                    if np.count_nonzero(n)<10:samples[1:]=np.nan
                    lo,hi=np.quantile(samples[1:],[.025,.975],axis=0)
                    for i,k in enumerate(terms):
                        out.append(dict(mode=mode,support=support,group=name,window=window,term=k,n=len(ids),sites=y.n.sum(),flank_sites=np.nan if gene else flank.loc[ids].n.sum(),estimate=samples[0,i],lo=lo[i],hi=hi[i],pos=(b[k]>1e-6).sum(),neg=(b[k]<-1e-6).sum()))
        for a,b,window in [('pc_late','pc_early','spatial'),('pc_late','pc_both','spatial'),('frank_late','frank_early','spatial'),('strong_loss','weak_loss','gene')]:
            if (a,window) not in scores or (b,window) not in scores:continue
            delta=scores[a,window]-scores[b,window]
            lo,hi=np.quantile(delta[1:],[.025,.975],axis=0)
            for i,k in enumerate(terms):
                out.append(dict(mode=mode,support=support,group=a+'_minus_'+b,window=window,term=k,estimate=delta[0,i],lo=lo[i],hi=hi[i]))
    return pd.DataFrame(out),pd.DataFrame(associations)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--control',choices=['both','WT1','WT2'],default='both')
    ap.add_argument('--summarize-only',action='store_true')
    args=ap.parse_args()
    chosen={'both':range(6),'WT1':[0,1,2,3],'WT2':[0,1,4,5]}[args.control]
    dest=K/f'same_regions_{args.control}.parquet'
    if not args.summarize_only:
        q=sections()
        d=pd.concat([inputs(chrom,q[q.chrom==chrom],chosen) for chrom in AUTO],ignore_index=True)
        d.to_parquet(dest,index=False)
    tab,cors=summaries(pd.read_parquet(dest))
    write(tab,O/f'same_regions_{args.control}.tsv.gz')
    write(cors,O/f'same_correlations_{args.control}.tsv')
    print(tab.query("mode=='r1_or_r2' and group in ['long_both','pc_late','pc_early','pc_late_minus_pc_early'] and term in ['raw_h','raw_s','raw_m','raw_clip','pub_h','ba_h']").pivot(index=['support','group','window'],columns='term',values='estimate').round(2).to_string())
