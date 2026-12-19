# research/reviews/final/legacy_gene_eligibility.py
"""Recount the GST/DNA comparison from inputs, check gene assignment and tied TSS.

First recover the portable R handoff without using its calls. Then examine a
second, stricter comparison. No legacy q values are used to assign the newer
count-based outcomes. The locus, width and opportunity checks are sensitivities,
not a formal test of a gene regulatory mechanism.
"""
from pathlib import Path
import hashlib
import os
import numpy as np
import scipy
from scipy.stats import t, false_discovery_control
from scipy.stats.contingency import odds_ratio
import pandas as pd

HERE=Path(__file__).resolve().parent
RESEARCH=HERE.parents[1]
LAB=Path(os.environ['REPOS'])/'mariner_hi-c'
DOWN=LAB/'biomodal/downstream'
DMRS=DOWN/'modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/DMR_20260402_191818'
COUNT=RESEARCH/'investigations/counts/results'
PORTABLE=HERE.parent/'audit_methylation/results/portable_correction'
AUTO=[f'chr{i}' for i in range(1,20)]
KEY=['gene','chrom','start','end']


def load(path, **kw):
    with path.open('rb') as stream: print(hashlib.file_digest(stream,'sha256').hexdigest(),path)
    return pd.read_table(path,quoting=3,**kw)


def save(data,name):
    data.to_csv(HERE/('eligibility_'+name+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.10g')


def read_dna():
    data=[]
    for mark in ['mc','hmc']:
        d=load(DMRS/f'DMR_{mark}_control__mutant_20260402_191818.bed')
        np.testing.assert_allclose(d.mod_difference,d.mean_mod_group_2-d.mean_mod_group_1,atol=1e-10)
        d['chrom']='chr'+d.Chromosome.astype(str).str.removeprefix('chr')
        d=d.rename(columns={'Name':'gene','Start':'start','End':'end',
                'mod_difference':mark+'_diff','dmr_qvalue':mark+'_q'})
        cols=KEY+['num_contexts',mark+'_diff',mark+'_q']
        data.append(d[cols].drop_duplicates())
    z=data[0].merge(data[1],on=KEY+['num_contexts'],validate='1:1')
    assert len(z)==len(data[0])==len(data[1])
    assert not z.isna().any().any() and (z.start<z.end).all()
    z['cg_coordination']=(z.mc_diff>0)&(z.hmc_diff<0)&(z.mc_q<.05)&(z.hmc_q<.05)
    print('Paired records',len(z),'ambiguous symbols among rows',z.gene.duplicated(keep=False).sum(),
          'opposing',z.cg_coordination.sum())
    return z[~z.gene.duplicated(keep=False)].set_index('gene')


def read_gst():
    source=load(LAB/'peaks/mecp2/MeCP2_annotated.txt')
    d=source[source.SYMBOL.notna()].copy()
    assert d.FDR.is_monotonic_increasing
    significant=d.FDR.lt(.05)
    assert (((d.Conc_mut-d.Conc_ctrl)*d.Fold)[significant]>0).all()
    assert (d.end-d.start+1==d.width).all()
    assert not d.duplicated(['seqnames','start','end']).any()
    d['gain']=(d.FDR<.05)&(d.Fold>0)
    d['dist']=d.distanceToTSS.abs()
    g=d.groupby('SYMBOL')
    # Ties are common because a peak can directly cover a TSS. In this table
    # first occurrence favors smaller FDR. A coordinate tie-break avoids that.
    first=d.loc[g.dist.idxmin()].set_index('SYMBOL')
    ties=d[d.dist==g.dist.transform('min')]
    by_position=ties.sort_values(['seqnames','start','end']).drop_duplicates('SYMBOL').set_index('SYMBOL')
    z=g.agg(GST_any_gain=('gain','any'),n=('gain','size'),gst_genes=('geneId','nunique'),
            gst_chroms=('seqnames','nunique'))
    z['GST_nearest_gain']=first.gain
    z['GST_by_position']=by_position.gain
    z['within_dist_1kb']=by_position.dist<=1000
    z['n_tied']=ties.groupby('SYMBOL').size()
    z['gain_ambiguous']=ties.groupby('SYMBOL').gain.nunique()>1
    z['geneId']=by_position.geneId
    z['GST_peak_chr']=by_position.seqnames
    z['GST_peak_start']=by_position.start
    z['GST_peak_end']=by_position.end
    z['gst_gene_start']=by_position.geneStart
    z['gst_gene_end']=by_position.geneEnd
    z['gst_gene_tss']=np.where(by_position.geneStrand.reindex(z.index)==1,z.gst_gene_start,z.gst_gene_end)
    assert set(by_position.geneStrand)=={1,2}
    return z,d


def input_tables():
    dna=read_dna()
    gst,all_peaks=read_gst()
    kr=load(DOWN/'data/k119ub_gene_signal.tsv').set_index('symbol')
    kr=kr[['chr','start','end','entrez_id']].add_prefix('kr_')
    neuronal=load(DOWN/'plots/visualizations/tables/72_neuronal_gene_set_go_derived.tsv').gene
    assert kr.index.is_unique and neuronal.is_unique
    z=dna.join(gst,how='inner',validate='1:1').join(kr,how='inner',validate='1:1')
    z.index.name='gene'
    z['is_neuronal']=z.index.isin(neuronal)
    check=load(PORTABLE/'74_measured_gene_universe_corrected.tsv').set_index('gene')
    assert check.index.is_unique and len(check)==len(z)==16886
    for c in ['chrom','start','end','cg_coordination','GST_nearest_gain','GST_any_gain','is_neuronal']:
        assert np.array_equal(z[c],check.loc[z.index,c]),c
    for c in ['mc_diff','hmc_diff','mc_q','hmc_q']:
        np.testing.assert_allclose(z[c],check.loc[z.index,c],atol=1e-12)
    # BED DNA [start,end). Peak and assigned transcript coordinates are 1-based closed.
    z['kr_aligned']=(z.chrom==z.kr_chr)&(z.start<z.kr_end)&(z.end>=z.kr_start)
    z['gst_gene_aligned']=(z.chrom==z.GST_peak_chr)&(z.start<z.gst_gene_end)&(z.end>=z.gst_gene_start)
    z['id_agrees']=(z.geneId==z.kr_entrez_id)&(z.gst_genes==1)&(z.gst_chroms==1)
    z['aligned']=z.kr_aligned & z.gst_gene_aligned & z.id_agrees
    z['gst_overlaps_dna']=(z.chrom==z.GST_peak_chr)&(z.start<z.GST_peak_end)&(z.end>=z.GST_peak_start)
    z['width_bp']=z.end-z.start
    for col in ['GST_nearest_gain','GST_by_position','GST_any_gain']:
        print(col,'median opportunities, DMR width and CpGs')
        print(z.groupby(col)[['n','width_bp','num_contexts']].median())
    print('Tied TSS, conflicting calls, nearest call switched',
          (z.n_tied>1).sum(),z.gain_ambiguous.sum(),(z.GST_by_position!=z.GST_nearest_gain).sum())
    print('Inconsistent or disjoint intervals',(~z[['kr_aligned','gst_gene_aligned','id_agrees','aligned']]).sum())
    print('Nearest peak in measured interval',pd.crosstab(z.GST_by_position,z.gst_overlaps_dna))
    # Can a different transcript/locus assigned to the same symbol alter an any-gain statement?
    peaks=all_peaks[all_peaks.SYMBOL.isin(z.index)].copy()
    peak_dna=z.loc[peaks.SYMBOL].reset_index()
    peaks=peaks.reset_index(drop=True)
    assert np.array_equal(peak_dna.gene,peaks.SYMBOL)
    local=(peaks.seqnames==peak_dna.chrom)&(peaks.start<=peak_dna.end)&(peaks.end>peak_dna.start)
    # Apply the genomic exclusions to peak coordinates as an additional check.
    # These intervals are the 401-bp summit measurements supplied for GST.
    from common import overlap_mask
    q=peaks[['seqnames','start','end']].rename(columns={'seqnames':'chrom'})
    q['start']-=1
    keep=q.chrom.isin(AUTO).to_numpy()
    for bpath in [LAB/'tads/cre_artifact_blacklist.bed',LAB/'abc/reference/mm10_merged_blacklist.bed']:
        mask=load(bpath,header=None,names=['chrom','start','end'],usecols=[0,1,2])
        keep &= ~overlap_mask(q,mask)
    z['any_local_clean']=z.index.isin(peaks.SYMBOL[local&keep])
    z['GST_local_clean_gain']=z.index.isin(peaks.SYMBOL[local&keep&peaks.gain])
    z['n_local_clean']=peaks[local&keep].groupby('SYMBOL').size().reindex(z.index,fill_value=0)
    z['any_assigned_clean']=z.index.isin(peaks.SYMBOL[keep])
    z['GST_assigned_clean_gain']=z.index.isin(peaks.SYMBOL[keep&peaks.gain])
    z['any_local']=z.index.isin(peaks.SYMBOL[local])
    z['GST_local_gain']=z.index.isin(peaks.SYMBOL[local&peaks.gain])
    bad=(~z.aligned)|z.gain_ambiguous
    save(z[bad].reset_index(),'exceptions')
    return z.reset_index()


def exact_counts(records):
    ar=load(COUNT/'genes_sex_batch_equivalence.tsv.gz').rename(columns={'name':'gene'})
    fit=load(COUNT/'genes_sex_batch_models.tsv.gz')
    calls=[]
    for measure,motion in [('mc',1),('hmc',-1)]:
        b=fit[(fit.mark==measure)&(fit.method=='edgeR')].set_index('source_idx')
        b=b.loc[ar.source_idx]
        np.testing.assert_allclose(false_discovery_control(b.p.to_numpy()),b.q,atol=1.e-12)
        calls.append(((b.q<.05)&(b.beta*motion>0)).to_numpy())
    assert np.array_equal(calls[0]&calls[1],ar.edge_opposed)
    d=records.merge(ar[KEY+['edge_opposed','analysis','mc_delta','hmc_delta','modc_delta','new_sites']],
                    on=KEY,how='inner',validate='1:1')
    print('counted coordinate matches',len(d),'eligible',d.analysis.sum(),'eligible and aligned',(d.analysis&d.aligned).sum())
    return d[d.analysis & d.aligned].copy()


def cells(x,y):
    return np.array([np.sum(x&y),np.sum(x&~y),np.sum(~x&y),np.sum(~x&~y)],int)


def crude(frame,flag,call):
    t=cells(frame[flag],frame[call])
    exact=odds_ratio(t.reshape(2,2))
    low,high=exact.confidence_interval()
    return dict(both=t[0],only_first=t[1],only_second=t[2],neither=t[3],
                conditional_odds=exact.statistic,exact_lo=low,exact_hi=high)


def estimands(d,flag,call,strata):
    k=d[flag].astype(int)
    y=d[call].astype(int)
    h=pd.DataFrame(dict(a=k*y,b=k*(1-y),c=(1-k)*y,d=(1-k)*(1-y)))
    # This exploratory sensitivity followed inspection of the archived rates.
    # Use the same power-of-two boundaries for both DNA definition choices.
    if strata:
        table=h.groupby([np.floor(np.log2(d[c])) for c in strata]).sum()
    else:
        table=h.sum().to_frame().T
    n1=table.a+table.b
    n0=table.c+table.d
    keep=(n1*n0>0)
    table=table[keep]
    n1=n1[keep]
    n0=n0[keep]
    w=n1*n0/(n1+n0)
    w=w/w.sum()
    p1=w@(table.a/n1)
    p0=w@(table.c/n0)
    mh=(table.a*table.d/(n1+n0)).sum()/(table.b*table.c/(n1+n0)).sum()
    return np.array([table.a.sum(),n1.sum(),table.c.sum(),n0.sum(),p1*100,p0*100,
                     (p1-p0)*100,np.log(mh),len(table),1/(w*w/n1).sum(),1/(w*w/n0).sum()])


def sensitivity(d):
    results=[]
    contrasts=[]
    assert set(d.chrom)==set(AUTO)
    for flag in ['GST_nearest_gain','GST_by_position','GST_any_gain','GST_local_gain',
                 'GST_local_clean_gain','GST_assigned_clean_gain']:
        if flag=='GST_local_gain':q=d[d.any_local]
        elif flag=='GST_assigned_clean_gain':q=d[d.any_assigned_clean]
        elif flag=='GST_local_clean_gain':q=d[d.any_local_clean]
        else:q=d
        for call in ['cg_coordination','edge_opposed']:
            variants=[[],['n'],['width_bp','num_contexts'],['n','width_bp','num_contexts']]
            if flag=='GST_local_clean_gain':variants.append(['n_local_clean','width_bp','num_contexts'])
            for fields in variants:
                v=estimands(q,flag,call,fields)
                minus=np.stack([estimands(q[q.chrom!=ch],flag,call,fields) for ch in AUTO])
                assert np.isfinite(v).all() and np.isfinite(minus).all()
                ci=t.ppf(.975,18)*np.sqrt(18)*minus.std(axis=0)
                out=dict(flag=flag,outcome=call,strata='+'.join(fields) or 'none',eligible=len(q),
                         gain_coord=int(v[0]),n_gain=int(v[1]),rest_coord=int(v[2]),n_rest=int(v[3]),
                         pct_gain=v[4],pct_rest=v[5],gap_pp=v[6],lo=v[6]-ci[6],hi=v[6]+ci[6],
                         mh_or=np.exp(v[7]),mh_lo=np.exp(v[7]-ci[7]),mh_hi=np.exp(v[7]+ci[7]),
                         n_strata=int(v[8]),ess_gain=v[9],ess_rest=v[10])
                results.append(out)
        # Size and direction without significance gates on either DNA form.
        for endpoint in ['mc_delta','hmc_delta','modc_delta']:
            a=q.loc[q[flag],endpoint]
            b=q.loc[~q[flag],endpoint]
            contrast=a.mean()-b.mean()
            omitted=np.array([a[q.chrom[a.index]!=ch].mean()-b[q.chrom[b.index]!=ch].mean() for ch in AUTO])
            margin=t.ppf(.975,18)*np.sqrt(18)*omitted.std()
            contrasts.append(dict(flag=flag,mark=endpoint,gain_n=len(a),other_n=len(b),gain_mean=a.mean(),
                                   other_mean=b.mean(),gap=contrast,lo=contrast-margin,hi=contrast+margin,
                                   gain_positive=(a>0).sum(),other_positive=(b>0).sum()))
    save(pd.DataFrame(results),'count_sensitivity')
    save(pd.DataFrame(contrasts),'magnitudes')
    print(pd.DataFrame(results).query("outcome=='edge_opposed'").to_string(index=False))


def per_pool(d):
    # Keep independent observed contrasts visible. These are four comparisons
    # on the same loci, with all controls separate from the mutant pools.
    raw=load(COUNT/'adult_genes_records.tsv.gz').rename(columns={'name':'gene'})
    pools=load(COUNT/'adult_samples.tsv')
    d=d.merge(raw[KEY+[c for c in raw if c.startswith('evoC-')]],on=KEY,validate='1:1',how='left')
    results=[]
    for mark in ['mc','hmc','modc']:
        values=[]
        for (sex,batch),p in pools.groupby(['sex','batch']):
            x=p.set_index('condition').sample_id.to_dict()
            assert len(p)==len(x)==2
            def frac(prefix):
                tot=d[prefix+'_total_c']
                assert (tot>0).all()
                return 100*d[prefix+'_'+mark]/tot
            delta=frac(x['mutant'])-frac(x['control'])
            values.append(delta)
            for label,mask in [('GST_by_position',d.aligned),('GST_any_gain',d.aligned),
                               ('GST_local_clean_gain',d.any_local_clean)]:
                a=delta[d[label]&mask]
                b=delta[~d[label]&mask]
                results.append(dict(sex=sex,batch=batch,control=x['control'],mutant=x['mutant'],
                                    flag=label,mark=mark,n_gain=len(a),n_other=len(b),gain_mean=a.mean(),
                                    other_mean=b.mean(),contrast=a.mean()-b.mean()))
        np.testing.assert_allclose(np.mean(values,axis=0),d[mark+'_delta'],atol=1e-7)
    save(pd.DataFrame(results),'pools')


def main():
    print('pandas',pd.__version__,'numpy',np.__version__,'scipy',scipy.__version__)
    z=input_tables()
    d=exact_counts(z)
    res=[]
    pops=[('all joint symbols',z),('coordinate concordant',z[z.aligned]),
          ('no TSS ties',z[z.aligned & (z.n_tied==1)]),('clean autosomal',d)]
    for name,frame in pops:
        for a,b in [('GST_nearest_gain','cg_coordination'),('GST_by_position','cg_coordination'),
                    ('GST_any_gain','cg_coordination'),('is_neuronal','cg_coordination'),
                    ('is_neuronal','GST_nearest_gain'),('is_neuronal','GST_by_position')]:
            res.append(dict(population=name,first=a,second=b,**crude(frame,a,b)))
    summary=pd.DataFrame(res)
    ref=load(PORTABLE/'74_pairwise_associations_corrected.tsv')
    for i,j in [(0,0),(2,1),(3,2),(4,3)]:
        v=summary.iloc[i]
        assert np.array_equal(v[['both','only_first','only_second','neither']].to_numpy(),
                              ref.iloc[j][['a_and_b','a_only','b_only','neither']].to_numpy())
        np.testing.assert_allclose(v.conditional_odds,ref.iloc[j].OR,rtol=2.e-4)
    print(summary.to_string(index=False))
    save(summary,'joint')
    d.to_csv(HERE/'eligibility_analyzed.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    print('local any tested',d.any_local.sum(),d.any_local_clean.sum(),'local gain',d.GST_local_gain.sum(),d.GST_local_clean_gain.sum())
    sensitivity(d)
    per_pool(d)


if __name__=='__main__': main()
