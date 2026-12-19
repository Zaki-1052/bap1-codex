# investigations/tet_reference/code/raw_profiles.py
"""Contrasts from exact centered R1 calls. Use the opposite reference strand
to estimate the baseline at each read, separately for each assay.
"""
from raw import *
from genes import primary,gene_groups
from spatial import panels,BOOT

def windows():
    e=read(O/'elements.tsv.gz')
    g,_=primary()
    out=[]
    tags=['gc_late_pc_late','gc_late_pc_neither','frank_late_pc_late','atac_loss_pc_late','pc_late','pc_both','pc_early','pc_late_distal','pc_late_isolated','pc_late_p7_0','pc_late_p7_2','pc_both_p7_2_distal']
    for name,mask in panels(e):
        if name not in tags:continue
        h=e[mask][['chrom','center']]
        for window,l,r in [('core',-200,201),('left',-2000,-500),('right',501,2001)]:
            out.append(h.assign(start=h.center+l,end=h.center+r,window='core' if window=='core' else 'flank',group=name))
    for name,mask in gene_groups(g):
        if name not in ['long','long_both','shorter_both','long_gc','long_neither','DMV','Hox','pc_expressed','Brd','Etv']:continue
        out.append(g.loc[mask,COLUMNS].assign(window='gene',group=name))
    return pd.concat(out,ignore_index=True)

def evaluate(x,assay,chrom,q):
    pos=x.pos.to_numpy()
    mark='m' if assay.endswith('Ox') else 's'
    sub=x['first'].eq(1).to_numpy()
    w=x['wtopp'+mark].to_numpy()
    p=x['p7opp'+mark].to_numpy()
    k=x['tkopp'+mark].to_numpy()
    y=x.y.to_numpy(float)
    early=x.block.lt(7).to_numpy()
    rows=[]
    for name,h in q.groupby('group'):
        used=np.zeros(len(pos),bool)
        for window,a in h.groupby('window'):
            mask=overlaps(pos,pos+1,a.start,a.end)&~used
            used|=mask
            for condition,ids,sig in [('raw',sub,y),('all',True,y),('p7',sub,y-p),('wt',sub,y-w),('wt_first_half',sub&early,y-w),('wt_last_half',sub&~early,y-w),('matched',sub&np.isfinite(k),y-w),('opp_mle',sub,k-w)]:
                use=mask & ids & np.isfinite(sig)
                rows.append(dict(assay=assay,chrom=chrom,group=name,window=window,method=condition,n=use.sum(),raw=y[use].sum(),total=sig[use].sum(dtype='f8')))
    return pd.DataFrame(rows)

def prepare(assays):
    data=[]
    q=windows()
    for assay in assays:
        d=pd.read_parquet(K/f'{assay}.parquet')
        for num,x in d.groupby('chr'):
            chrom=f'chr{num}'
            data.append(evaluate(x,assay,chrom,q[q.chrom==chrom]))
        print(assay,len(data))
    return pd.concat(data)

def combine(d):
    results=[]
    for (group,method),h in d.groupby(['group','method']):
        records={}
        for window,g in h.groupby('window'):
            sums=g.pivot(index='chrom',columns='assay',values='total').reindex(AUTO,fill_value=0).fillna(0)
            counts=g.pivot(index='chrom',columns='assay',values='n').reindex(AUTO,fill_value=0).fillna(0)
            mat=np.vstack([np.ones(19),BOOT])
            den=mat@counts.to_numpy()
            if (den<1).any() or (den[0]<50).any():continue
            vals=pd.DataFrame(100*(mat@sums.to_numpy())/den,columns=sums.columns)
            m=vals.tkOx-vals.wtOx
            s=vals.tkBs-vals.wtBs
            records[window]=(dict(m=m,s=s,h=s-m,**{k:vals[k] for k in vals}),counts.sum().to_dict())
        if 'core' in records and 'flank' in records:
            records['coreMinusFlank']=({k:v-records['flank'][0][k] for k,v in records['core'][0].items()},{})
        for window,(vals,n) in records.items():
            for key,v in vals.items():
                lo,hi=np.quantile(v[1:],[.025,.975])
                results.append(dict(group=group,method=method,window=window,term=key,mean=v.iloc[0],lo=lo,hi=hi,**n))
    out=pd.DataFrame(results)
    print(out.query("method=='wt' and term in ['m','h','s']").pivot(index=['group','window'],columns='term',values='mean').round(2).to_string())
    write(out,O/'raw_contrasts.tsv.gz')

if __name__=='__main__':
    if len(sys.argv)>1:
        for assay in sys.argv[1:]:
            write(prepare([assay]),O/f'{assay}_by_chrom.tsv.gz')
    else:
        combine(pd.concat([read(O/f'{lab}_by_chrom.tsv.gz') for lab in RUNS.values()]))
