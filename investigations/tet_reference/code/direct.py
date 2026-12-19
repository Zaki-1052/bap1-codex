# investigations/tet_reference/code/direct.py
"""Fixed windows, matched dyads and stratified counts in the full raw libraries."""
from raw_profiles import windows,primary,panels,gene_groups
from measure_pc import *
from full_counts import MODES as STORED_MODES
MODES=STORED_MODES+['r1_or_r2']
from public_sra import ACCESSIONS
import argparse

ORDER=['SRR13665299','SRR13665300','SRR13665291','SRR13665297','SRR13665292','SRR13665298']
LABELS=['tkOx','tkBs','wt1Ox','wt1Bs','wt2Ox','wt2Bs']

def targets():
    q=windows()
    e=read(O/'elements.tsv.gz')
    names=['pc_late_p7_0_distal','pc_early_distal','gc_late','gc_early','frank_early','frank_late','frank_late_pc_early','frank_early_pc_late','gc_late_pc_early','gc_early_pc_late','atac_loss','atac_gain']
    rows=[q]
    for name,mask in panels(e):
        if name not in names:continue
        h=e[mask][['chrom','center']]
        for win,l,r in [('core',-200,201),('flank',-2000,-500),('flank',501,2001)]:
            rows.append(h.assign(start=h.center+l,end=h.center+r,window=win,group=name))
    g,_=primary()
    a=read(O/'gene_regions.tsv.gz',low_memory=False)
    for name in ['Gpr63','Calb1','Grid2']:
        rows.append(a[(a.segment=='body')&a.name.eq(name)][COLUMNS].assign(window='gene',group=name))
    # Putative active genes with similar direction of normal maturation in both
    # systems. Selection uses one disjoint methylation split and is descriptive.
    from genes import split_values,trajectories
    u,v=split_values(g)
    for name,sel in trajectories(g,u,v):
        if name in ['active_both_convert','active_pc_clear','active_pc_h_low','active_pc_h_high','active_ba_h_low','active_ba_h_high']:
            rows.append(g[sel][COLUMNS].assign(window='gene',group=name))
    for tag,filename in [('tails','transfer_genes.tsv.gz'),('paired','raw_gene_pairs.tsv')]:
        v=read(O/filename)
        for level in ['strong_loss','weak_loss']:
            rows.append(v.loc[v['tail']==level,COLUMNS].assign(window='gene',group=tag+'_'+level))
    out=pd.concat(rows,ignore_index=True)
    assert set(names).issubset(set(out.group))
    return out

def indexsets(p,q):
    for name,h in q.groupby('group'):
        taken=np.zeros(len(p),bool)
        for window,tbl in h.groupby('window'):
            # Combine neighboring sites. A core in this set has priority over
            # any flanking window from the same set.
            a=np.searchsorted(p,tbl.start)
            b=np.searchsorted(p,tbl.end)
            z=np.bincount(a,minlength=len(p)+1)-np.bincount(b,minlength=len(p)+1)
            flag=(np.cumsum(z[:-1])>0)&~taken
            taken|=flag
            yield (name,window),np.flatnonzero(flag).astype('i4')

def matched(c,n,minimum,tag,out,p7,wt,tk):
    use=(n>=minimum).all(1)
    vals=c[use]/n[use]
    s=vals[:,1::2]
    m=vals[:,::2]
    h=s-m
    # Ideal two-channel MLE, including the boundary s<m.
    dec=np.maximum(0,h)
    total=vals.sum(0,dtype='f8')
    extra={}
    for i,name in enumerate(['tk','wt1','wt2'] if c.shape[1]==6 else ['tk','comparator']):
        extra.update({name+'_projected':dec[:,i].sum(dtype='f8'),name+'_conflict':np.sum(h[:,i]<0),name+'_one_each':(s[:,i]*(1-m[:,i])).sum(dtype='f8')})
    refs={}
    for t,y in [('P7',p7),('WT',wt),('TK',tk)]:
        ok=use&np.isfinite(y[:,0])
        refs[t+'_n']=ok.sum()
        refs[t+'_h']=y[ok,1].sum(dtype='f8')
        refs[t+'_m']=y[ok,0].sum(dtype='f8')
    out.append(dict(support=tag,n=use.sum(),**dict(zip(LABELS if c.shape[1]==6 else ['tkOx','tkBs','refOx','refBs'],total)),**extra,**refs))

def sites(k,n,p7,wt,tk):
    rows=[]
    # Compare the same strand, or allow either strand if all sample pairs
    # have coverage for a dyad. Count-weight each within-sample dyad.
    matched(k,n,1,'strand6',rows,p7,wt,tk)
    c=k.reshape(-1,2,6).sum(1,dtype=np.int32)
    d=n.reshape(-1,2,6).sum(1,dtype=np.int32)
    def mean_strands(x):
        z=x.reshape(-1,2,2)
        den=np.isfinite(z[:,:,0]).sum(1)
        return np.nansum(z,axis=1)/np.where(den[:,None]>0,den[:,None],np.nan)
    refs=[mean_strands(z) for z in [p7,wt,tk]]
    matched(c,d,1,'dyad6',rows,*refs)
    for i in [1,2]:
        keep=[0,1,i*2,i*2+1]
        matched(c[:,keep],d[:,keep],1,'dyad4_wt'+str(i),rows,*refs)
    poolc=np.column_stack([c[:,:2],c[:,2:4]+c[:,4:6]])
    pooln=np.column_stack([d[:,:2],d[:,2:4]+d[:,4:6]])
    matched(poolc,pooln,1,'dyad4_pool',rows,*refs)
    matched(poolc,pooln,2,'dyad4_pool_depth2',rows,*refs)
    return rows

def details(chrom,p,groups,mode,n,c,p7,wt,tk,dens):
    # Reference fields are from the other strand of the same CpG.
    b=lambda q:np.digitize(q,[.15,.50,.85]).astype(np.int32)
    state=16*dens+4*b(p7.sum(1))+b(p7[:,0])
    valid=np.isfinite(p7[:,0])
    summary=[]
    bysite=[]
    for (name,win),j in groups:
        sub=(2*j[:,None]+np.array([0,1],dtype='i4')).ravel()
        meta=dict(chrom=chrom,group=name,window=win,mode=mode,reference=len(j))
        a=sites(c[sub],n[sub],p7[sub],wt[sub],tk[sub])
        bysite.extend([dict(**meta,**r) for r in a])
        # Measured-strand raw counts for each run. Matching weights are
        # calculated only after aggregating across chromosomes.
        u=sub[valid[sub]]
        st=state[u]
        dd={'P7_eligible':np.bincount(st,minlength=64)}
        for k,lab in enumerate(LABELS):
            w=n[u,k]
            baseline=p7[u,0] if k%2==0 else p7[u].sum(1)
            dd[lab+'_n']=np.bincount(st,weights=w,minlength=64)
            dd[lab+'_c']=np.bincount(st,weights=c[u,k],minlength=64)
            dd[lab+'_p']=np.bincount(st,weights=w*baseline,minlength=64)
            dd[lab+'_obs']=np.bincount(st,weights=(w>0),minlength=64)
        summary.append(pd.DataFrame({**meta,'stratum':np.arange(64),**dd}))
    return pd.concat(summary,ignore_index=True),pd.DataFrame(bysite)

def main(modes,chroms,suffix):
    assert set(ORDER)==set(ACCESSIONS)
    q=targets()
    raw,site=[],[]
    for chrom in chroms:
        with np.load(K/f'{chrom}.npz') as f:
            p=f['p']
            refs=f['raw'][:,::-1,1:,:].reshape(-1,3,2)
            refs=np.maximum(refs,0)
        sets=list(indexsets(p,q[q.chrom==chrom]))
        density=np.searchsorted(p,p+101)-np.searchsorted(p,p-100)
        d=np.digitize(density,[3,6,10]).repeat(2).astype('i4')
        for mode in modes:
            total=np.empty((len(p)*2,6),dtype='i4')
            mods=np.empty_like(total)
            for j,run in enumerate(ORDER):
                with np.load(K/'full'/run/f'{chrom}.npz') as f:
                    if mode=='r1_or_r2':
                        # Use one mate per cytosine to avoid duplicate counts
                        # where the mates overlap. Individual runs may differ.
                        a=f['r1'];b=f['r2'];absent=~a.any(axis=1)
                        a[absent]=b[absent]
                    else:a=f[mode]
                    total[:,j]=a.sum(1)
                    mods[:,j]=a[:,1]
            print(chrom,mode,total.sum(0),flush=True)
            one,paired=details(chrom,p,sets,mode,total,mods,*[refs[:,j,:] for j in range(3)],d)
            raw.append(one);site.append(paired)
    pd.concat(raw,ignore_index=True).to_parquet(O/f'direct_bins{suffix}.parquet',index=False)
    write(pd.concat(site,ignore_index=True),O/f'direct_position_sums{suffix}.tsv.gz')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--modes',nargs='+',choices=MODES,default=MODES)
    ap.add_argument('--chroms',nargs='+',choices=AUTO,default=AUTO)
    ap.add_argument('--suffix',default='')
    args=ap.parse_args()
    main(args.modes,args.chroms,args.suffix)
