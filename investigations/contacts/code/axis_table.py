# investigations/contacts/code/axis_table.py
"""Prepare fixed bins for comparing total CG modification with its 5hmC share."""
from common import *
from multi25 import CORE,RR,metadata
import bioframe as bf
import pyarrow as pa

pa.set_cpu_count(1);pa.set_io_thread_count(1)
ABCREF=RR/'results/core'
KEY=['chrom','start','end']
MARKS_TEST=['ub','ac','me3','atac','k36me2','k36me3','ring','z','zac','zub','gst']
PANEL=['mc','hmc','total','fraction']

def overlaps(pos,reg):
    return np.searchsorted(np.sort(reg.start.to_numpy()),pos,side='right')>np.searchsorted(
        np.sort(reg.end.to_numpy()),pos,side='right')

def cpg_bins(calls,idxs,n,eligible):
    k=idxs[eligible]
    count=np.bincount(k,minlength=n)
    records=[count]
    for m in [0,1]:
        # Mean of the fractions within each genotype, at exactly the same sites.
        val=calls[eligible,:,m]
        x=val[:,4:].mean(axis=1)-val[:,:4].mean(axis=1)
        vals=np.bincount(k,weights=x,minlength=n)
        records.append(np.divide(vals,count*10,out=np.full(n,np.nan),where=count>0))
    return records

def components(d):
    # Contrast the exact fractions, then check the two modified states sum to the total.
    for pfx in ['adult','P12']:
        for mark in PANEL:
            d[f'{pfx}_{mark}_pooled']=d[f'{pfx}_{mark}_baseline']+.5*d[f'{pfx}_{mark}_response']
        total=d[f'{pfx}_total_response']; m=d[f'{pfx}_mc_response']; h=d[f'{pfx}_hmc_response']
        np.testing.assert_allclose(total,m+h,atol=1.e-10,equal_nan=True)
        tc=d[f'{pfx}_total_baseline']
        hc=d[f'{pfx}_hmc_baseline']
        fc=hc/tc
        fm=(hc+h)/(tc+total)
        d[f'{pfx}_amount_term']=total*(fc+fm)/2
        d[f'{pfx}_composition_term']=(tc+total/2)*(fm-fc)
        np.testing.assert_allclose(h,d[f'{pfx}_amount_term']+d[f'{pfx}_composition_term'],atol=1.e-10,equal_nan=True)
    return d

def independent_ranks(frame,meta,out):
    for age in ['P12','adult']:
        for mark in (MARKS_TEST if age=='adult' else ['ub','ac','me3']):
            g=meta[meta.stage.eq(age)&meta.mark.eq(mark)]
            c=g[g.condition=='ctrl'].track
            m=g[g.condition=='mut'].track
            assert len(c)==len(m)>0
            x=frame[g.track]
            center=x.median(axis=0)
            assert center.min()>0
            normalized=x/center
            y=np.log2(normalized+.1)
            out[f'{age}_{mark}_logdiff']=y[m].mean(axis=1)-y[c].mean(axis=1)
            out[f'{age}_{mark}_logmean']=y.mean(axis=1)
            out[f'{age}_{mark}_meanrank']=out[f'{age}_{mark}_baseline']+out[f'{age}_{mark}_response']/2
            if mark in ['ub','k36me2','me3']:
                for h in [0,1]:
                    subset=list(c)[h::2]+list(m)[h::2]
                    ranks=x[subset].rank(axis=0,pct=True)*100
                    out[f'{age}_{mark}_half{h}']=ranks[list(m)[h::2]].mean(axis=1)-ranks[list(c)[h::2]].mean(axis=1)
        pc='adult' if age=='adult' else 'P13'
        cm=[pc+'_'+i for i in CONTROLS]; mm=[pc+'_'+i for i in MUTANTS]
        x=frame[cm+mm].rank(axis=0,pct=True)*100
        out[f'{pc}_meanpc']=frame[cm+mm].mean(axis=1)
        out[f'{pc}_rankdiff']=x[mm].mean(axis=1)-x[cm].mean(axis=1)
        for j in range(3):
            out[f'{pc}_lib{j}']=frame[mm[j]]-frame[cm[j]]
    return out

def make():
    d=pd.read_parquet(CACHE/'multi25_effects.parquet',use_threads=False)
    raw=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean').reset_index(drop=True)
    assert d[KEY].equals(raw[KEY])
    d=components(d)
    tracks,samples,md=metadata()
    independent_ranks(raw,tracks,d)
    for i in [1,2]:
        sub=md[md.stage.eq('adult') & md.batch.eq(str(i))]
        for mark in PANEL:
            m=sub[sub.mark.eq(mark)&sub.condition.eq('mut')].track
            c=sub[sub.mark.eq(mark)&sub.condition.eq('ctrl')].track
            assert len(m)==len(c)==2
            d[f'adult_{mark}_batch{i}']=100*(raw[m].mean(axis=1)-raw[c].mean(axis=1))
            d[f'adult_{mark}_control{i}']=100*raw[c].mean(axis=1)
    for mark in PANEL:
        sel=d.ncg>=10
        np.testing.assert_allclose(d.loc[sel,f'adult_{mark}_response'],
           (d.loc[sel,f'adult_{mark}_batch1']+d.loc[sel,f'adult_{mark}_batch2'])/2,rtol=1.e-8,atol=1.e-9)
    for col in ['ntss','adult_H2AK119ub_fold','P12_H2AK119ub_fold','P12_H3K27me3_fold',
                'adult_H3K27me3_fold','P13_me3_bp','adult_me3_bp','P13_ac_bp','adult_ac_bp',
                'P13_ub_bp','adult_ub_bp','shared','never','me3_shared_bp']:
        d[col]=raw[col]
    return d.copy()

def append_context(d):
    inputs=[]
    intervals={}
    for tag in ['genes','islands','atac','ac','ub']:
        source=ABCREF/f'{tag}.tsv.gz'; inputs.append(source)
        beds=pd.read_csv(source,sep='\t')
        if tag=='genes': beds=beds[beds.gene_type=='protein_coding'].copy()
        beds=beds[KEY]
        intervals[tag]=beds
        d[f'{tag}_bp']=bf.coverage(d[KEY],beds)['coverage'].to_numpy()
    exclusion=pd.concat([intervals[t] for t in ['islands','atac','ac']],ignore_index=True)
    exclusion['start']=(exclusion.start-2000).clip(lower=0)
    exclusion['end']+=2000
    masks=bf.merge(exclusion)
    sources=CORE/'cg'
    out=[]
    for chrom,region in d.groupby('chrom',sort=False):
        with np.load(sources/f'{chrom}.npz') as z:
            ids=z['sample_id'].astype(str)
            sel=np.array([not 'P12' in s for s in ids])
            assert np.all(['ctrl' in s for s in ids[sel][:4]]) and np.all(['mut' in s for s in ids[sel][4:]])
            pos=z['pos'];calls=z['rates']
        ok=np.all(calls>=0,axis=(1,2))
        ix=pos[ok]
        k=ix//25000; n=k.max()+1
        split=overlaps(ix,masks[masks.chrom==chrom])
        genic=overlaps(ix,intervals['genes'].loc[intervals['genes'].chrom.eq(chrom)])
        agg={'chrom':chrom,'start':np.arange(n)*25000}
        data=calls[ok][:,sel]
        for nm,subset in [('all',np.ones(len(ix),bool)),('far',~split),('near',split),('distal',~split&~genic)]:
            vals=cpg_bins(data,k,n,subset)
            for t,v in zip(['n','mc','hmc'],vals,strict=True): agg[nm+'_'+t]=v
            agg[nm+'_total']=vals[1]+vals[2]
        out.append(pd.DataFrame(agg))
    d=d.merge(pd.concat(out),on=['chrom','start'],how='left',validate='one_to_one')
    assert d.all_n.fillna(0).eq(d.ncg).all()
    for k in ['mc','hmc','total']:
        ok=d.ncg>=10
        np.testing.assert_allclose(d.loc[ok,'adult_'+k+'_response'],d.loc[ok,'all_'+k],rtol=1.e-4,atol=.00002)
    for k in ['nref','ncg','genes_bp','islands_bp','atac_bp','ac_bp','ub_bp','ntss']:
        d['log_'+k]=np.log1p(d[k])
    d['fraction_covered']=d.ncg/d.nref.clip(lower=1)
    print('Total and filtered bins',len(d),d.ncg.ge(10).sum())
    print('Total and retained sites',d.ncg.sum(),d.far_n.sum(),d.near_n.sum(),d.distal_n.sum())
    file_index(inputs,'axis_annotation_files.tsv')
    return d

def main():
    info()
    d=append_context(make())
    d.to_parquet(CACHE/'axis25.parquet',index=False)
    print(d.groupby(['flip','both']).ncg.agg(['size','median']))
if __name__=='__main__': main()
