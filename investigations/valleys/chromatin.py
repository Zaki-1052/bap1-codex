# investigations/valleys/chromatin.py
"""Raw activity, RING1B and other chromatin shifts at sites identified in control DNA."""
from read_support import *


def same_locations(x,m,block):
    # Absolute CPM differences and within-library log ratios to the 501–2,000 bp flanks.
    new={}
    keep=['H3K27ac_late','ATAC_late','H3K27me3_late','H3K4me3_late','H3K27ac_early','H3K27me3_early','ring','ring_extra']
    for tag in keep:
        s=m[m.assay.eq(tag)]
        if tag=='H3K4me3_late':s=s[s['sample']!='SRR37101533']
        ia=s.index[s['gt']=='ctrl']
        ib=s.index[s['gt']=='mut']
        assert len(ia)==len(ib)>0
        cur=block[:,:,s.index]
        for j,zone in enumerate(['core','near']):
            u=cur[:,j]
            flank=cur[:,2]
            for method,vals in [('rate',u),('flank',np.log2((u+.25)/(flank+.25*3000/[401,1001][j])))]:
                col='_'.join([tag,zone,method])
                a=vals[:,s['gt'].eq('ctrl').to_numpy()]
                b=vals[:,s['gt'].eq('mut').to_numpy()]
                if method=='rate':new[col+'_change']=np.log2((b.mean(1)+.25)/(a.mean(1)+.25))
                else:new[col+'_change']=b.mean(1)-a.mean(1)
                new[col+'_min_gap']=b.min(1)-a.max(1)
                new[col+'_max_gap']=b.max(1)-a.min(1)
    return pd.DataFrame(new)


def signs(x,m,data):
    tables={}
    for name in ['q30','unique']:
        tables[name]=same_locations(x,m,data[FILTER.index(name)])
    summaries=[];frames=[]
    for (e,l,mode),idx,ab in sets():
        if mode!='observed':continue
        for group,studied in [('R_gain',idx[ab[0]>0]),('R_below',idx[ab[1]>0])]:
            core=x.iloc[studied].copy()
            delta=core[f'core_adult_total_B{3-l}_d'].to_numpy()
            fields=['panel','chrom','row','center','nearest_name','ctrl_ac','young_ac','ub_direction','ac_direction','atac_direction','me3_direction']
            frame=core[fields].assign(group=group,early=e,late=l,DNA=delta)
            for name,st in tables.items():
                frame=pd.concat([frame,st.iloc[studied].add_prefix(name+'_')],axis=1)
                for width,kind in product(['core','near'],['rate','flank']):
                    covariates={}
                    for tag in ['H3K27ac_late','H3K27me3_late','ATAC_late','H3K4me3_late','ring','ring_extra']:
                        v=st.iloc[studied]
                        prefix=f'{tag}_{width}_{kind}_'
                        covariates[tag]=np.column_stack([v[prefix+c] for c in ['change','min_gap','max_gap']])
                    ac=covariates['H3K27ac_late'];tr=covariates['H3K27me3_late'];op=covariates['ATAC_late']
                    for rule,sel in [('up',0),('strict',1)]:
                        pos={k:t[:,sel]>1.e-6 for k,t in covariates.items()}
                        aa,bb,cc=ac[:,sel]>1.e-6,tr[:,sel]>1.e-6,op[:,sel]>1.e-6
                        summaries.append(dict(group=group,early=e,late=l,filter=name,width=width,kind=kind,rule=rule,
                          n=len(delta),n_down5=int(np.sum(delta< -5)),**{k:int(y.sum()) for k,y in pos.items()},
                          ac_me3=int(np.sum(aa&bb)),atac_me3=int(np.sum(cc&bb)),all3=int(np.sum(aa&bb&cc)),
                          all3_earlier_ring=int(np.sum(aa&bb&cc&pos['ring_extra'])),
                          all3_down5=int(np.sum(aa&bb&cc&(delta< -5)))))
            frames.append(frame)
    write(pd.DataFrame(summaries),TAB/'concordance.tsv')
    pd.concat(frames,ignore_index=True).to_parquet(TAB/'chromatin_per_peak.parquet',index=False,compression='zstd')
    print(pd.DataFrame(summaries).query("width=='near' and group=='R_gain' and rule=='up' and filter=='unique'").to_string(index=False))


def main():
    p=ArgumentParser()
    p.add_argument('key',choices=['base','me1','ub','full_ac','full_ub'])
    key=p.parse_args().key
    x,_=load()
    m=meta(key)
    z=read_matrix(x,m)
    print('array',z.shape,flush=True)
    ass=pd.read_parquet(TAB/'fate_assignments.parquet',use_threads=False)
    per,libraries,stats=library_contrasts(x,m,z,ass)
    write(per,TAB/f'{key}_raw_splits.tsv.gz',float_format='%.10g')
    write(libraries,TAB/f'{key}_raw_libraries.tsv.gz',float_format='%.10g')
    write(stats,TAB/f'{key}_raw_effects.tsv.gz',float_format='%.10g')
    show=stats.query("window=='near' and filter=='unique' and model=='observed'")
    print(show.pivot(index='assay',columns='statistic',values='delta').round(3).to_string())
    if key=='base':signs(x,m,z)


if __name__=='__main__':main()
