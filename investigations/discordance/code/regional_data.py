# investigations/discordance/code/regional_data.py
"""Join the Opus quiet-chromatin maps, 25 kb active signals and sample-resolved integer CG data."""
from regions import R,W,TAB,BIG,MASK,KEY,ATAC,AC,AUTO,read,write,hash_file,pd,np,overlap_mask
from profiles import assay_meta
from common import OUT
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys

PREV=W/'retained/contacts'
OPUS=R/'investigations/ub_composition'
ACQ=R/'investigations/acquisition/results'
CACHE=BIG/'regional'
BINS=25000
DNA_KEYS=['M','H','T','share']
MARKS=['ub','ac','me3','atac','k36me2','k36me3','ring','z']
EARLY=['ub','ac','me3']
QUANT=['total','fraction','mc','hmc']
FIELDS=['log_nref','fraction_covered','log_genes_bp','log_islands_bp','log_ntss','log_atac_bp','log_ac_bp','log_ub_bp',
        'gc_frac','cac_number','cac_coverage','cc_number']
LATER=['P13_meanpc','P13_change','adult_meanpc','adult_change','P13_ctrl','adult_ctrl']
RNA=['cov_mean','cov_change','cov_log','cov_logfold','near_100_mean','near_100_change','near_500_mean','near_500_change',
     'te_exp','te_delta','te_n','wb_exp','wb_delta','p12_exp','p12_delta','dev_exp','dev_delta','cov_count','clear_all_0','clear_all_100']
MASKED=['kept_bp','ub_outside','full_n','full_fraction','full_total','far_CAC_diff','far_CC_diff','distal_n','distal_total']
OTHER=['both','flip','nref','ncg','genes_bp','ntss','islands_bp','ac_bp','atac_bp','ub_bp']
CCOLS=KEY+FIELDS+LATER+RNA+MASKED+OTHER+['all_'+k+'_diff' for k in ['CAC','CC','CTC','other_CA']]+[
    'all_CAC_base','all_CAC_n','emseq_CAC','wgbs_CAC','emseq_CC','wgbs_CC','wgc_delta_pool',
    'adult_gst_response','adult_gst_baseline']+[f'{age}_{key}_{term}' for age,keys in [('P12',EARLY),('adult',MARKS)] for key in keys for term in
    ['response','meanrank','logdiff','baseline']]+[f'{age}_{key}_response' for age in ['P12','adult'] for key in QUANT]

def dna(chrom):
    from measure import bases
    ref,p,obs,den=bases(chrom)
    k=p//BINS
    size=ref[-1]//BINS+1
    counts=np.bincount(k,minlength=size)
    recorded=dict(chrom=chrom,start=np.arange(size)*BINS,exact_n=counts)
    for i in range(16):
        for j,label in enumerate('MHT'):
            s=np.bincount(k,weights=100.*obs[:,i,j]/den[:,i],minlength=size)
            recorded[label+str(i)]=np.divide(s,counts,out=np.full(size,np.nan),where=counts>0)
    df=pd.DataFrame(recorded)
    print(chrom,len(df),counts.sum(),flush=True)
    df.to_parquet(CACHE/f'{chrom}.parquet',index=False)

def chromatin():
    x=pd.read_parquet(TAB/'grid_counts.parquet')
    m=assay_meta()
    columns={}
    for label,f in m[m.main&m.kind.eq('count')].groupby('arm'):
        t=np.log2((x[f.index].to_numpy()+.5)*1e6/f.lib.to_numpy())
        # Each matched date has equal weight. Assay-specific global shifts add constants.
        vals=[]
        for j,(date,a) in enumerate(f.groupby('collection')):
            grp=np.stack([t[:,f.index.get_indexer(a.index[a['gt']==g])].mean(1) for g in ['ctrl','mut']])
            vals.append(grp)
            columns[f'{label}_date{j}']=grp[1]-grp[0]
        avg=np.mean(vals,axis=0)
        columns[label+'_raw']=avg[1]-avg[0]
        columns[label+'_level']=avg.mean(axis=0)
        columns[label+'_rawctrl']=avg[0]
    return pd.concat([x[['chrom','start']],pd.DataFrame(columns)],axis=1)

def combine():
    x=pd.read_parquet(PREV/'context25.parquet',columns=CCOLS,use_threads=False)
    assert len(x)==87797 and (x.end-x.start==25000).all() and (x.start%25000==0).all()
    assert not x.duplicated(KEY).any()
    raw=pd.concat([pd.read_parquet(CACHE/f'{c}.parquet',use_threads=False) for c in AUTO])
    x=x.merge(raw,on=['chrom','start'],how='left',validate='one_to_one')
    x=x.merge(chromatin(),on=['chrom','start'],how='left',validate='one_to_one')
    assert x.exact_n.le(x.ncg).all() and x.exact_n.ge(1).all()
    print('old support',len(x),'dyads',x.ncg.sum(),'integer',x.exact_n.sum())
    x['mb']=x.start//1000000
    x['chr_n']=x.chrom.str[3:].astype(int)
    x['valid']=~overlap_mask(x,MASK)&x.exact_n.ge(10)&x.all_CAC_diff.notna()
    assert np.isfinite(x.loc[x.valid,['all_CAC_diff','all_CC_diff','all_CTC_diff','all_other_CA_diff']]).all(axis=None)
    # Validate orientation on the same grid, before excluding the expanded Cre interval.
    info=[]
    for age,offset in [('adult',8),('P12',0)]:
        for part,nums in [('all',[0,1,2,3]),('1',[0,2]),('2',[1,3])]:
            mat={}
            for k in 'THM':
                mat[k]=x[[k+str(i+offset) for i in range(8)]].to_numpy()
            mat['share']=100*mat['H']/(mat['M']+mat['H'])
            for k,y in mat.items():
                ctrl=y[:,nums].mean(axis=1)
                mut=y[:,[i+4 for i in nums]].mean(axis=1)
                col=age+'_'+k
                if part=='all':
                    x[col]=mut-ctrl
                    x[col+'_ctrl']=ctrl
                    old=x[f'{age}_'+dict(T='total',H='hmc',M='mc',share='fraction')[k]+'_response']
                    info.append([col,np.corrcoef(mut-ctrl,old)[0,1],np.median(abs(mut-ctrl-old)),np.max(abs(mut-ctrl-old))])
                else:
                    x[col+'_'+part]=mut-ctrl
                    x[col+'_ctrl'+part]=ctrl
    release=pd.DataFrame(info,columns=['field','r','med_abs_gap','largest_abs_gap'])
    print(release)
    write(release,TAB/'release_check.tsv')
    assert np.min(release.r)>.95
    maps=read(OPUS/'results/map_pc1.tsv')[['chrom','mb','ub_map','me1_map']]
    for f in ['map_intergenic_by_date.tsv.gz']:
        d=read(OPUS/'results'/f)
        assert not d.duplicated(['chrom','mb','mark','cls','date']).any()
        q=d.pivot_table(index=['chrom','mb'],columns=['mark','cls'],values='lr')
        q.columns=[a+'_'+b for a,b in q.columns]
        maps=maps.join(q,on=['chrom','mb'],how='left',validate='one_to_one')
    x=x.merge(maps,on=['chrom','mb'],how='left',validate='many_to_one')
    # Remove the whole 1 Mb when that map could contain a Cre-linked bin.
    x['map_ok']=x.ub_map.notna()&~((x.chrom=='chr8')&x.mb.between(30,71))&~((x.chrom=='chr6')&x.mb.eq(64))
    print('valid',x.valid.sum(),'with 1 Mb',sum(x.valid&x.map_ok),'complete windows with EM',x.all_CAC_diff.count())
    dst=TAB/'regional.parquet'
    tmp=TAB/'regional_new.pq'
    x.to_parquet(tmp,index=False,compression='zstd')
    if dst.exists():
        prev=pd.read_parquet(dst)
        assert x[prev.columns].equals(prev)
        print('Previously retained fields identical')
    tmp.replace(dst)
    paths=[PREV/'context25.parquet',OPUS/'results/map_pc1.tsv',OPUS/'results/map_intergenic_by_date.tsv.gz',
           TAB/'grid_counts.parquet',TAB/'marks.tsv',TAB/'marks_qc.tsv',TAB/'mask.tsv.gz',ACQ/'tiles.tsv']
    write(pd.DataFrame([[p,p.stat().st_size,hash_file(p)] for p in paths],columns=['path','bytes','sha256']),TAB/'regional_inputs.tsv')

def launch(c):
    subprocess.run([sys.executable,'-u',__file__,c],check=True)
if __name__=='__main__':
    CACHE.mkdir(exist_ok=True)
    if len(sys.argv)>1:
        if sys.argv[1]=='combine':combine()
        else:dna(sys.argv[1])
    else:
        with ThreadPoolExecutor(4) as pool:list(pool.map(launch,AUTO))
        combine()
