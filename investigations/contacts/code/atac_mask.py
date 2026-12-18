# investigations/contacts/code/atac_mask.py
"""Recalculate adult modification fractions away from several ATAC definitions."""
from common import *
from axis_table import ABCREF,CORE,RR,overlaps,metadata
from axes import cohort, UK, PC, K3, PANEL, benchmark, ADJUST
from raw_maps import chromsizes
import bioframe as bf
import h5py
import pyarrow as pa
from scipy.stats import spearmanr

pa.set_cpu_count(1);pa.set_io_thread_count(1)
MASKS=['summit','full','consensus','combined','intergenic_far']

def margin(b):
    return bf.merge(b[['chrom','start','end']].assign(start=(b.start-2000).clip(lower=0),end=b.end+2000))

def inputs():
    tracks,samples,md=metadata()
    ac=pd.read_csv(ABCREF/'ac.tsv.gz',sep='\t')
    atac=pd.read_csv(ABCREF/'atac.tsv.gz',sep='\t')
    summit=atac[atac.valid_summit].copy()
    summit=margin(summit.assign(start=summit.center,end=summit.center+1))
    cgi=pd.read_csv(ABCREF/'islands.tsv.gz',sep='\t')
    genes=pd.read_csv(ABCREF/'genes.tsv.gz',sep='\t')
    pc=genes[genes.gene_type=='protein_coding']
    consensus=read_bed(MAR/'peaks/atac_seq/consensus_all.bed')
    combined=margin(pd.concat([atac,ac,cgi],ignore_index=True))
    masks={'summit':summit,'full':margin(atac),'consensus':margin(consensus),'combined':combined,
           'intergenic_far':bf.merge(pd.concat([combined[['chrom','start','end']],pc[['chrom','start','end']]]))}
    print('ATAC full peaks',len(atac),'valid summit',int(atac.valid_summit.sum()),'consensus',len(consensus))
    ub=tracks[(tracks.stage=='adult')&(tracks.mark=='ub')].sort_values(['condition','replicate']).track.to_list()
    assert len(ub)==12
    return masks,ub

def calc(rates,bins,mask,n):
    k=bins[mask]
    count=np.bincount(k,minlength=n)
    classified=rates[mask]
    result={'n':count}
    comp=np.empty((n,8,2))
    for sample in range(8):
        for j in [0,1]:
            x=np.bincount(k,weights=classified[:,sample,j],minlength=n)
            comp[:,sample,j]=np.divide(x,10*count,out=np.full(n,np.nan),where=count>0)
    total=comp.sum(axis=2)
    share=100.*np.divide(comp[:,:,1],total,out=np.full_like(total,np.nan),where=total>0)
    for mark,x in [('mc',comp[:,:,0]), ('hmc',comp[:,:,1]), ('total',total), ('fraction',share)]:
        if mark=='fraction':
            assert np.array_equal(np.isfinite(x),total>0)
        else:
            assert np.isfinite(x[count>=10]).all()
        result[mark]=x[:,4:].mean(axis=1)-x[:,:4].mean(axis=1)
        if mark in ['total','fraction']:
            for i in range(8): result[f'{mark}_lib{i+1}']=x[:,i]
    return result

def build():
    d=cohort()
    masks,tracks=inputs()
    out=[]
    for chrom,sub in d.groupby('chrom',sort=False):
        length=chromsizes()[chrom]
        n=(length+24999)//25000
        with np.load(CORE/'cg'/f'{chrom}.npz') as h:
            pos=h['pos']; rates=h['rates']; ids=h['sample_id'].astype(str)
        ok=np.all(rates>=0,axis=(1,2))
        pos=pos[ok]; rates=rates[ok][:,8:,:]
        assert np.all(['ctrl' in s for s in ids[8:12]]) and np.all(['mut' in s for s in ids[12:]])
        group={'chrom':chrom,'start':np.arange(n)*25000}
        for key,reg in masks.items():
            b=reg[reg.chrom==chrom]
            accepted=~overlaps(pos,b)
            v=calc(rates,pos//25000,accepted,n)
            group.update({key+'_'+k:y for k,y in v.items()})
        # 50 bp signal tiles. Omit any tile that touches an expanded full ATAC interval.
        mask=masks['full']; mask=mask[mask.chrom==chrom]
        starts=np.arange(0,length,50)
        accept=np.searchsorted(mask.start.to_numpy(),starts+50,side='left')==np.searchsorted(
            mask.end.to_numpy(),starts,side='right')
        assert (mask.start.to_numpy()[1:]>mask.end.to_numpy()[:-1]).all()
        den=np.bincount(starts[accept]//25000,minlength=n)
        group['kept_bp']=den*50
        for track in tracks:
            with h5py.File(CORE/'signal'/f'{track}.h5','r') as w: y=w[chrom][:]
            score=np.bincount(starts[accept]//25000,weights=y[accept],minlength=n)
            group[track]=np.divide(score,den,out=np.full(n,np.nan),where=den>0)
        out.append(pd.DataFrame(group))
        print(chrom,'common CpGs',len(pos),'outside ATAC',int(group['full_n'].sum()))
    y=pd.concat(out)
    merged=d.merge(y,on=['chrom','start'],how='left',validate='one_to_one')
    for here,prev in [('combined','far'),('intergenic_far','distal')]:
        np.testing.assert_allclose(merged[here+'_n'],merged[prev+'_n'])
        for m in ['mc','hmc','total']:
            np.testing.assert_allclose(merged[here+'_'+m],merged[prev+'_'+m],atol=1.e-8,equal_nan=True)
    ranks=merged[tracks].rank(axis=0,pct=True)*100
    merged['ub_outside']=ranks[tracks[6:]].mean(axis=1)-ranks[tracks[:6]].mean(axis=1)
    np.testing.assert_allclose(merged.kept_bp.ge(0).mean(),1)
    merged.to_parquet(CACHE/'atac_mask.parquet',index=False)
    file_index([ABCREF/(k+'.tsv.gz') for k in ['atac','ac','islands','genes']]+[
        MAR/'peaks/atac_seq/consensus_all.bed',RR/'results/core/individual_tracks.tsv'],'atac_mask_files.tsv')
    return merged

def analyze(d):
    rows=[];deltas=[];grid=[]
    for key in MASKS+['full_cleanub']:
        label='full' if key=='full_cleanub' else key
        has_sites=d[label+'_n'].ge(10)
        finite_share=d[label+'_fraction'].notna()
        print('excluded undefined share',key,d.loc[has_sites&~finite_share,['chrom','start',label+'_n']].to_dict('records'))
        z=d[has_sites&finite_share].copy()
        if key=='full_cleanub':
            z=z[z.kept_bp>=12500].copy()
            z[UK]=z.ub_outside
        cols=[UK,PC,K3]+[label+'_'+m for m in PANEL]
        corr=z[cols].corr(method='spearman')
        for k in [UK,PC,K3]:
            rows.append([key,k,len(z),int(z[label+'_n'].sum()),*corr.loc[k,cols[3:]].to_list()])
        for u in [1,5]:
            for p in [1,5]:
                uq=pd.qcut(z[UK],5,labels=False)+1
                pq=pd.qcut(z[PC],5,labels=False)+1
                s=z[uq.eq(u)&pq.eq(p)]
                grid.append([key,u,p,len(s),*s[cols[3:]].mean().to_list()])
        # Hold baseline annotations fixed. The clean-ub variant replaces the H2Aub response only.
        models={'noU':ADJUST+[PC,K3],'noP':ADJUST+[UK,K3],'all':ADJUST+[UK,PC,K3]}
        _,di=benchmark(z,{m:label+'_'+m for m in PANEL},models,[('noU','all'),('noP','all')])
        deltas.append(di.assign(mask=key))
    tab=pd.DataFrame(rows,columns=['mask','predictor','bins','sites',*PANEL])
    print(tab.round(4).to_string(index=False))
    tsv(tab,'atac_mask_summary.tsv')
    tsv(pd.concat(deltas,ignore_index=True),'atac_mask_adjusted.tsv')
    tsv(pd.DataFrame(grid,columns=['mask','U','P','bins',*PANEL]),'atac_mask_corners.tsv')
if __name__=='__main__':
    info()
    df=build() if len(sys.argv)==1 else pd.read_parquet(CACHE/'atac_mask.parquet',use_threads=False)
    analyze(df)
