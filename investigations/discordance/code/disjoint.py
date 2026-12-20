# investigations/discordance/code/disjoint.py
"""Use distinct donors for predictor and response, retaining the geographic comparison."""
import numpy as np
import pandas as pd
from regional_model import data,features,standardized_predict,loss_summary,prepare,TAB,write
from composition import (COORD,NONCG,LINK,R,ORDER,AUTO,read,avg,KEY)
from scipy.stats import spearmanr

def pilot():
    t=data()
    marks,terms=features(t,'raw')
    # F1,F2 are the two adult female contrasts. The four donors used in both pilot studies are male.
    link=read(LINK,low_memory=False)
    assert len(link[link.pilot.notna()])==4 and link[link.pilot.notna()].sex.eq('M').all()
    for sex,ix in [('F',[0,1]),('M',[2,3])]:
        for outcome in ['T','share']:
            y=np.stack([t[f'T{j}'] if outcome=='T' else 100*t[f'H{j}']/(t[f'H{j}']+t[f'M{j}']) for j in range(8,16)],axis=1)
            x=y[:,4:]-y[:,:4]
            assert np.max(abs(x.mean(axis=1)-t['adult_'+outcome]))<1.e-6
            t[sex+'_'+outcome]=x[:,ix].mean(axis=1)
    labels=['F_T','F_share','M_T','M_share']
    base=marks['no_histone_U']
    full=marks['all']
    models={'none':base,'Ub':full}
    nest=[('none','Ub','Ub')]
    for k,u in [('pilot_em',['emseq_CAC']),('pilot_wg',['wgbs_CAC']),('pilots',['emseq_CAC','wgbs_CAC']),
                ('CC',['emseq_CC','wgbs_CC']),('merged',['all_CAC_diff']),('GST',['adult_gst_response'])]:
        models[k]=base+u
        models[k+'_U']=full+u
        nest.extend([(k,k+'_U','Ub_after_'+k),('Ub',k+'_U',k+'_after_Ub')])
    # Keep the same cohort for every pilot contrast. Exclude both H3K36me2/3 and the adult
    # control from the K36 pools' batch in a second analysis of female F1 alone.
    t=t.dropna(subset=['emseq_CAC','wgbs_CAC','emseq_CC','wgbs_CC']).copy()
    t['F1_T']=t.T12-t.T8
    t['F1_share']=100*(t.H12/(t.H12+t.M12)-t.H8/(t.H8+t.M8))
    output=[]
    blocks=[]
    for assay,ys in [('standard',labels),('remove_K36',['F1_T','F1_share'])]:
        use=models if assay=='standard' else {k:[s for s in x if 'k36' not in s] for k,x in models.items()}
        col=list(dict.fromkeys(sum(use.values(),[])))
        for cohort in ['all','local']:
            d=prepare(t,cohort,col,ys)
            preds=standardized_predict(d,use,ys)
            summary,blk=loss_summary(d,preds,ys,nest)
            output.append(summary.assign(setting=assay,cohort=cohort))
            blocks.append(blk.assign(setting=assay,cohort=cohort))
    ans=pd.concat(output)
    write(ans,TAB/'disjoint_predictions.tsv')
    write(pd.concat(blocks),TAB/'disjoint_blocks.tsv.gz')
    print(ans[ans.cohort.eq('all')].pivot(index='comparison',columns='outcome',values='delta').round(5).to_string())

def gene_table():
    g=pd.read_parquet(TAB/'genes_chemistry.parquet')
    g=g.loc[g.clean_v2&g.defined].copy()
    cg=read(NONCG/'deep_gene.tsv.gz').rename(columns={'chr':'chrom'})
    look=read(LINK)[['em_sample','sample']].drop_duplicates().set_index('sample').em_sample.loc[ORDER].tolist()
    t=read(NONCG/'deep_counts.tsv.gz')
    ca=t.pivot(index='gene_id',columns='sample_id',values='CA_meth_reads')[look]/t.pivot(index='gene_id',columns='sample_id',values='CA_total_coverage')[look]*100
    for i in range(4):
        cg['ca'+str(i)]=(ca.iloc[:,i+4]-ca.iloc[:,i]).reindex(cg.gene_id).to_numpy()
    v=cg.loc[cg.analysis,KEY+['gene_id','ca0','ca1','ca2','ca3','CA_d_ols_lambda','CA_d_raw','CA_edger_logFC','CA_d_quantile',
                             'CA_d_subtract_lambda','CY_d_raw']]
    assert np.max(abs(avg(v,'ca')-v.CA_d_raw))<1.e-8
    g=g.merge(v,on=KEY+['gene_id'],validate='one_to_one')
    q=pd.read_parquet(NONCG/'combined_intervals.parquet',filters=[('feature','=','gene')]).rename(columns={'chr':'chrom'})
    assert not q.duplicated(KEY).any()
    q['CAC']=100*(q.CAC_mut-q.CAC_ctrl)/q.CAC_n
    g=g.merge(q[KEY+['CAC','CAC_n']],on=KEY,validate='one_to_one')
    rna=read(R/'investigations/rna/tables/salmon_adult_adjusted_genes.tsv')
    g=g.merge(rna.loc[rna.in_model,['gene_id','log2FoldChange','baseMean']],on='gene_id',how='left',validate='one_to_one')
    print('matched gene bodies',len(g),'RNA',g.log2FoldChange.notna().sum())
    g.to_parquet(TAB/'chemistry_link.parquet',index=False,compression='zstd')
    return g

def gene_correlations():
    f=gene_table()
    out=[]
    for group,mask in [('all',f.index>=0),('long',f.width.ge(50000)),('isolated_long',f.width.ge(50000)&f.isolated),
                       ('short',f.width.lt(10000)),('reciprocal',f.oppose)]:
        d=f[mask]
        r={'all':[0,1,2,3],'batch1':[0,2],'batch2':[1,3],'male':[2,3],'female':[0,1]}
        doses={name:avg(d,'ca',v) for name,v in r.items()}
        doses.update({s:d[s].to_numpy() for s in ['CAC','CA_d_raw','CA_d_quantile','CA_edger_logFC','CA_d_subtract_lambda','CA_d_ols_lambda','CY_d_raw','log2FoldChange']})
        for source,readout in [('male','female'),('female','male'),('batch1','batch2'),('batch2','batch1')]+[(a,'all') for a in doses if a not in r]:
            a=doses[source]
            effects={k:avg(d,k,r[readout]) for k in ['T','M','H','F','amount','composition']}
            for k,b in effects.items():
                ok=np.isfinite(a)&np.isfinite(b)
                v=spearmanr(a[ok],b[ok]).statistic
                # Re-rank after leaving a chromosome out.
                if source in ['all','CA_d_raw','CAC','male','female','log2FoldChange'] and group in ['all','isolated_long']:
                    omit=[spearmanr(a[ok&h],b[ok&h]).statistic for h in [d.chrom.ne(c).to_numpy() for c in AUTO]]
                    half=np.std(omit)*np.sqrt(18)*2.100922
                else:half=np.nan
                out.append([group,source,readout,k,ok.sum(),v,v-half,v+half])
    a=pd.DataFrame(out,columns=['genes','predictor','CG_evaluation','metric','n','rho','genome_lo','genome_hi'])
    print(a[a.genes.isin(['all','isolated_long'])].pivot(index=['genes','predictor','CG_evaluation'],columns='metric',values='rho').round(3).to_string())
    write(a,TAB/'gene_associations.tsv')
if __name__=='__main__':
    pilot()
    gene_correlations()
