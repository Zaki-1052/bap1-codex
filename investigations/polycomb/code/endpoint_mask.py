# investigations/polycomb/code/endpoint_mask.py
"""Remeasure the same H3K27me3 benchmark on the 8 matched adult alignments.

Estimate the ratio to the control reference boundary. At the smaller depth,
avoid transferring the per-site QL significance labels from the original
libraries. Technical changes are paired within an actual sequencing run.
"""
import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.stats import t

from mask_quantify import PANEL,source
from helpers import TAB,read,write

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
POS=['chrom','start','end']


def arms():
    called=read(TAB/'raw_adult_site_map30.tsv.gz')
    d=called[called.primary].reset_index(drop=True)
    reported=read(TAB/'residue_genes_initial_locations.tsv')
    chosen=reported[reported.confirmed=='higher']
    assert len(d)==4752 and len(reported)==760 and len(chosen)==44
    assert reported.landmark.isin(d.landmark).all() and reported.landmark.is_unique
    d['gene_panel']=d.landmark.isin(reported.landmark)
    d['three_mark']=d.landmark.isin(chosen.landmark)
    assert d[d.three_mark].below.all() and d.gain_below.sum()==1685 and d.new_site.sum()==54
    known=d.set_index('landmark').loc[reported.landmark]
    np.testing.assert_array_equal(known[POS],reported[POS])
    assert (d.end-d.start).eq(4001).all()
    return d


def assay(regions):
    cov=read(PANEL).iloc[:8].reset_index(drop=True)
    original=read(TAB/'raw_adult_samples.tsv')
    assert cov.run_accession.equals(original.key) and cov.condition.equals(original.condition)
    assert cov.stage.eq('adult').all() and cov.condition.to_list()==['ctrl','mut']*4
    assert cov.rep.tolist()==[1,1,2,2,3,3,4,4]
    index_cols=['state','ch','mapq','first','second','len1','len2']
    totals={m:np.zeros((len(regions),len(cov)),dtype=int) for m in ['hard','full']}
    for i,r in enumerate(cov.itertuples(index=False)):
        path,proof=source(r)
        assert proof['selected']==2000000
        for mode,y in totals.items():
            labels=[mode+'_'+k for k in index_cols]
            obs=pd.read_parquet(path,columns=labels,use_threads=False)
            obs.columns=index_cols
            keep=(obs.state==3)&obs.ch.between(1,19)&(obs.mapq>=30)
            assert len(obs)==proof['posttrim'] and keep.sum()==proof[mode+'_high']
            v=obs[keep].reset_index(drop=True)
            a=v['first'].to_numpy(dtype='i8')
            b=v['second'].to_numpy(dtype='i8')
            lower=np.minimum(a,b)
            last=np.maximum(a+v.len1.to_numpy(),b+v.len2.to_numpy())-1
            assert (last>=lower).all()
            mid=(lower+last)//2
            for c,ix in regions.groupby('chrom').indices.items():
                w=regions.iloc[ix]
                positions=np.sort(mid[v.ch.eq(int(c[3:])).to_numpy()])
                y[ix,i]=np.searchsorted(positions,w.end)-np.searchsorted(positions,w.start)
                j=ix[0]
                assert y[j,i]==np.sum((positions>=regions.start.iat[j])&(positions<regions.end.iat[j]))
        print(r.run_accession,'checked both references',flush=True)
    return cov,totals


def bounds(x):
    assert len(x)==4 and np.isfinite(x).all()
    width=t.ppf(.975,3)*x.std(ddof=1)/2.
    return {'mean':x.mean(),'low':x.mean()-width,'high':x.mean()+width}


def main():
    d=arms()
    raw=read(TAB/'raw_adult_active_map30.tsv.gz').set_index('landmark').loc[d.landmark]
    ref=read(TAB/'raw_adult_reference_map30.tsv.gz')
    ref=ref[~ref.held].reset_index(drop=True)
    assert len(ref)==11393 and (~ref.near_active).sum()==11303
    np.testing.assert_array_equal(raw[POS],d[POS])
    query=pd.concat([d,ref],ignore_index=True)[['landmark',*POS]]
    assert query.landmark.is_unique and (query.end-query.start).eq(4001).all()
    s,subsets=assay(query)
    prior=read(TAB/'mask_subset_counts.tsv.gz')
    prior=prior[prior.panel=='summit'].set_index('key').loc[d.landmark]
    np.testing.assert_array_equal(prior[POS],d[POS])
    for label,table in subsets.items():
        names=[r+'_'+label for r in s.run_accession]
        np.testing.assert_array_equal(table[:len(d)],prior[names])
    original=np.vstack([raw[s.run_accession],ref[s.run_accession]])
    modes={'original':original,**subsets}
    sites=d[['landmark',*POS,'new_site','gene_panel','three_mark','gain','loss','above','below','gain_below']].copy()
    groups={'all':np.ones(len(d),bool),'low_gains':d.gain_below,'other_genes':d.gene_panel&~d.three_mark,
            'three_mark':d.three_mark,'new_peaks':d.new_site}
    details=[];samples=[];summary=[]
    controls=s.condition.eq('ctrl').to_numpy()
    for label,flag in [('primary',np.ones(len(ref),bool)),('disjoint',~ref.near_active)]:
        profiles={}
        for mode,obs in modes.items():
            data=obs[:len(d)]
            baseline=obs[len(d):][flag]
            middle=np.median(baseline,axis=0)
            assert middle.min()>0
            cutoff=np.quantile((baseline/middle)[:,controls].mean(axis=1),.1)
            x=data/middle
            if mode=='original':
                common=read(TAB/'raw_adult_thresholds.tsv')
                threshold=common[(common['mode']=='map30')&(common.reference==label)&(common['quantile']==.1)].cutoff.item()
                np.testing.assert_allclose(cutoff,threshold,atol=1.e-12)
                if label=='primary':
                    np.testing.assert_allclose(x[:,controls].mean(axis=1),d.ref_ctrl,atol=1.e-7)
                    np.testing.assert_allclose(x[:,~controls].mean(axis=1),d.ref_mut,atol=1.e-7)
            profiles[mode]=x/cutoff
            if label=='primary':
                sites[mode+'_ctrl']=profiles[mode][:,controls].mean(axis=1)
                sites[mode+'_mut']=profiles[mode][:,~controls].mean(axis=1)
                for i,k in enumerate(s.run_accession):
                    query[mode+'_'+k]=obs[:,i]
            for i,r in enumerate(s.itertuples(index=False)):
                details.append(dict(reference=label,profile=mode,run=r.run_accession,condition=r.condition,rep=r.rep,
                                   reference_n=int(flag.sum()),median=middle[i],benchmark=cutoff,expected=cutoff*middle[i]))
        for group,tag in groups.items():
            for gt in ['ctrl','mut']:
                condition=s.condition.eq(gt).to_numpy()
                point={}
                for mode,signal in profiles.items():
                    matrix=signal[tag][:,condition]
                    individual=matrix.mean(axis=1)
                    per_sample=matrix.mean(axis=0)
                    point[mode]=per_sample
                    key=dict(reference=label,profile=mode,group=group,condition=gt)
                    summary.append(dict(**key,measure='fraction_of_boundary',n=len(individual),
                           below=int((individual<1).sum()),below_in_all_four=int((matrix.max(axis=1)<1).sum()),
                           zero=int((individual==0).sum()),median=np.median(individual),
                           maximum=individual.max(),**bounds(per_sample)))
                    for value,run in zip(per_sample,s.run_accession[condition],strict=True):
                        samples.append(dict(**key,run=run,score=value))
                shift=point['full']-point['hard']
                summary.append(dict(reference=label,profile='full_minus_hard',group=group,condition=gt,
                     measure='paired_difference',n=int(np.sum(tag)),**bounds(shift)))
    out=pd.DataFrame(summary)
    for suffix,tab in [('calibration.tsv',pd.DataFrame(details)),('groups.tsv',out),('samples.tsv',pd.DataFrame(samples)),
                        ('sites.tsv.gz',sites),('counts.tsv.gz',query)]:
        write(tab,TAB/('endpoint_mask_'+suffix))
    print(out[(out.reference=='primary')&(out.condition=='mut')].round(5).to_string(index=False))


if __name__=='__main__':
    main()

