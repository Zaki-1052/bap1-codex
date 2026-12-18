# investigations/noncg/code/dna_matched_summary.py
"""Evaluate the sequence-matched contrast without a local regression model."""
from dna_matched import *
from reagent_libraries import fit

def load_data():
    pairs=pd.read_parquet(OUT/'motif_matched_pairs.parquet')
    obs=[]
    for chrom in AUT:
        a=pd.read_parquet(DNA/f'{chrom}_observations.parquet')
        a['chr']=chrom
        a['local_id']=a.index
        obs.append(a)
    q=pd.concat(obs,ignore_index=True)
    assert q.groupby(['chr','local_id']).size().max()==1
    q.to_parquet(OUT/'motif_matched_signals.parquet',index=False,compression='zstd')
    index=q.set_index(['chr','local_id'])
    for segment in ['CAC','CTC']:
        ix=index.index.get_indexer(pd.MultiIndex.from_arrays([pairs.chr,pairs[segment+'_id']]))
        assert (ix>=0).all()
        assert np.array_equal(pairs[segment+'_start'].to_numpy(),q.start.to_numpy()[ix])
        pairs[segment+'_id']=ix
    return pairs,q

def run():
    pairs,obs=load_data()
    meta=track_table()
    estim=[];lib=[];qc=[];locus=[]
    for subset,allpairs in pairs.groupby('subset'):
        for selector in SELECTORS:
            keys=dict(subset=subset,selector=selector)
            groups={};detailed={};sizes={}
            for k,sign in [(1,'high'),(-1,'low')]:
                d=allpairs.loc[allpairs[selector]==k].copy()
                assert d.groupby(['chr','tile_start']).size().max()==1
                n=len(d)
                sizes['n_'+sign]=n
                chrom=d.chr.str.removeprefix('chr').astype(int).to_numpy()
                x=obs.iloc[d.CAC_id.to_numpy()]
                y=obs.iloc[d.CTC_id.to_numpy()]
                assert np.array_equal(x.chr,d.chr) and np.array_equal(y.chr,d.chr)
                info=dict(**keys,group=sign,n=n,n_chrom=len(set(chrom)),n_CpG=d.CAC_CG.mean(),mean_delta_CAC=(d.CAC_CAC-d.CTC_CAC).mean(),
                          mean_delta_GC=(d.CAC_GC-d.CTC_GC).mean(),max_gap_GC=np.max(np.abs(d.CAC_GC-d.CTC_GC)),
                          median_separation=np.median(np.abs(d.CAC_start-d.CTC_start)))
                for label,dat in [('CAC',x),('CTC',y)]:
                    for field in ['n_sites','mc_ctrl','mc_mut','hmc_ctrl','hmc_mut']:
                        info[f'{label}_{field}']=dat[field].mean()
                qc.append(info)
                raw_x=x[meta.track].to_numpy('f8')
                raw_y=y[meta.track].to_numpy('f8')
                signals=[]
                for raw in [raw_x,raw_y]:
                    s=np.vstack([np.bincount(chrom,weights=v,minlength=20)[1:] for v in raw.T]).T
                    full=s.sum(0)
                    signals.append(np.vstack([full,full-s]))
                xx,yy=signals
                assert (xx>0).all() and (yy>0).all()
                groups[sign]=np.log2(xx/yy)
                detailed[sign]=(raw_x,raw_y)
                for stage in ['adult','P13','P12']:
                    ok=meta.mark.eq('gst')&meta.stage.eq(stage)&meta.role.eq('primary')
                    c=(ok&meta.condition.eq('ctrl')).to_numpy()
                    m=(ok&meta.condition.eq('mut')).to_numpy()
                    delta=lambda u:np.log2((u[:,m].mean(1)+.25)/(u[:,c].mean(1)+.25))
                    local=delta(raw_x)-delta(raw_y)
                    locus.append(dict(**keys,group=sign,n=n,stage=stage,mean=local.mean(),median=np.median(local),
                                      q10=np.quantile(local,.1),q90=np.quantile(local,.9),
                                      n_greater=(local>0).sum(),n_tied=(local==0).sum(),n_less=(local<0).sum()))
            for label,mat in [('high',groups['high']),('low',groups['low']),('difference',groups['high']-groups['low'])]:
                values=meta[['track','mark','stage','condition','batch','replicate','role']].copy()
                values['log2ratio']=mat[0]
                for sign,(x,y) in detailed.items():
                    values[sign+'_mean_CAC']=x.mean(0)
                    values[sign+'_mean_CTC']=y.mean(0)
                lib.append(values.assign(**keys,**sizes,level=label))
                for (stage,mark),g in values.groupby(['stage','mark']):
                    sections=[('primary',g[g.role=='primary'])]
                    if stage=='adult' and mark=='gst':sections+=list(g.groupby('batch'))
                    for batch,sub in sections:
                        assert sub.track.is_unique
                        tt=mat[1:,sub.index.to_numpy()]
                        j=tt[:,sub.condition.eq('mut').to_numpy()].mean(1)-tt[:,sub.condition.eq('ctrl').to_numpy()].mean(1)
                        r=fit(sub)
                        estim.append(dict(**keys,**sizes,level=label,stage=stage,mark=mark,batch=batch,**r,
                                          jack_se=np.sqrt(18*np.var(j)),min_drop_chr=j.min(),max_drop_chr=j.max()))
    pd.DataFrame(qc).to_csv(OUT/'motif_matching_balance.tsv',sep='\t',index=False)
    pd.DataFrame(locus).to_csv(OUT/'motif_matched_loci.tsv',sep='\t',index=False)
    pd.concat(lib,ignore_index=True).to_csv(OUT/'motif_matched_libraries.tsv.gz',sep='\t',index=False,float_format='%.9g')
    s=pd.DataFrame(estim)
    s.to_csv(OUT/'motif_matched_contrasts.tsv',sep='\t',index=False,float_format='%.9g',na_rep='NA')
    t=s.query("selector=='emseq_CAother' and level=='difference' and batch=='primary'")
    print(t.pivot_table(index='subset',columns=['stage','mark'],values='diff_log2ratio').round(4).to_string())
    print(t.query("stage=='adult' and mark=='gst'").round(5).to_string(index=False))

if __name__=='__main__':run()
