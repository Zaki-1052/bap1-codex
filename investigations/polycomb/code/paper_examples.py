# investigations/polycomb/code/paper_examples.py
"""Enumerate all prespecified candidates around four highlighted genes.

The draft does not specify the exact intervals in the two upstream locus
views. Do not silently choose one matching the expected H3K27me3 profile.
"""
from joint import calibrated,classify
from anchors import *
from regions import genes
from coding_counts import roster
import fragment_quant as fq
import argparse

LOCI=['Rims1','Mctp1','Lsamp','Zbtb20']
def generate():
    g=genes()
    example=g[g.name.isin(LOCI)&g.gene_type.eq('protein_coding')]
    assert len(example)==4 and example.name.nunique()==4
    sites=read_panel(use='all')
    sites=sites[sites.direction.eq('gain')].copy()
    public=pd.read_parquet(RET/'riegman/contacts.parquet',use_threads=False)
    primary=read(TAB/'joint_sites_all.tsv.gz')
    rows=[];pairs=[]
    for gene in example.itertuples(index=False):
        a=sites[sites.chrom.eq(gene.chrom)].copy()
        inside=gene.name in ['Lsamp','Zbtb20']
        sign=1 if gene.strand=='+' else -1
        a['to_tss']=sign*(a.center-gene.tss)
        if inside:
            a=a[a.center.ge(gene.start)&a.center.lt(gene.end)].copy()
        else:a=a[a.to_tss.ge(-500000)&a.to_tss.lt(0)].copy()
        a=a.reset_index(drop=True)
        a['locus']=gene.name
        a['locus_tss']=gene.tss
        a['locus_context']='body' if inside else 'upstream'
        pos=point(a)
        a['intergenic']=~overlap_mask(pos,g)
        a['intergenic4k']=~overlap_mask(center_window(a,4001),g)
        a['outside_coding']=~overlap_mask(pos,g[g.gene_type.eq('protein_coding')])
        a['candidate']=a.epi_ac & (inside|a.intergenic)
        a['primary']=a.landmark.isin(primary.landmark)
        a['nearest_start_of_locus']=a.tss_dist.eq(a.to_tss.abs())
        a['nearest_coding_start_of_locus']=a.tss_dist_coding.eq(a.to_tss.abs())
        q=public[public.bait_chrom.eq(gene.chrom)&public.bait_start.le(gene.tss)&public.bait_end.gt(gene.tss)]
        p=q[['pif_'+k for k in COLUMNS]].set_axis(COLUMNS,axis=1)
        a['normal_partner']=overlap_mask(pos,p)
        a['normal_active_partner']=overlap_mask(pos,p[q.active])
        a['normal_partner_region']=overlap_mask(center_window(a,4001),p)
        i,j=find_overlaps(center_window(a,4001),p).T
        pairs.append(pd.concat([a.iloc[i][['landmark','chrom','center','locus','locus_tss']].reset_index(drop=True),
            q.iloc[j][['interaction_ID','bait_position','PIF_position','active','bait_ensembl_transcript_name']].reset_index(drop=True)],axis=1))
        rows.append(a)
    y=pd.concat(rows,ignore_index=True).sort_values(['locus','center'])
    assert y.landmark.is_unique
    y=classify(calibrated(y,'all')[0],'holdout')
    y['upper_early_lower_K36']=y.early.eq(3)&y.k36.eq(1)
    z=y[y.primary].set_index('landmark')
    ref=primary.set_index('landmark').loc[z.index]
    for k in ['early','k36','ref_mut','ref_ctrl','relative_new']:np.testing.assert_allclose(ref[k],z[k])
    fields=['locus','locus_context','locus_tss','to_tss','landmark',*COLUMNS,'center','candidate','primary','epi_ac','ac_loss',
       'wt_active_enh','intergenic','intergenic4k','outside_coding','tss_dist','tss_dist_coding','nearest_start_of_locus',
       'nearest_coding_start_of_locus','normal_partner','normal_active_partner','normal_partner_region','Fold','FDR','epi_me3',
       'epi_me3_mut','me3_gain','relative_new','cross','upper_early_lower_K36','e_me3_d','me3_d','ref_ctrl','ref_mut','k36me2_d',
       'k36me3_d','ac_d','ub_d','k27me1_d','atac_d','ring_d','pc_d','mc_d','hmc_d','sum_d','ext_ac_P60']
    write(y[fields],TAB/'paper_site_candidates.tsv')
    write(pd.concat(pairs,ignore_index=True),TAB/'paper_site_contacts.tsv')
    print(y.groupby('locus')[['candidate','intergenic','epi_ac','ac_loss','primary','normal_partner_region']].sum())
    print(y[y.candidate][['locus','landmark','center','primary','ac_loss','normal_partner_region','Fold','ac_d','e_me3_d',
                'me3_d','ref_mut','k36me2_d','cross','relative_new']].round(3).to_string(index=False))

def readouts(lab):
    x=read(TAB/'paper_site_candidates.tsv')
    meta=roster(lab)
    data=[]
    for q in meta.itertuples():
        src=fq.DEST/(q.key+'.parquet')
        import json
        idx=json.loads((fq.DEST/(q.key+'.json')).read_text())
        assert idx['sha256']==hash_file(src) and idx['source']==q.sha256
        u=pd.read_parquet(src,use_threads=False).set_index('landmark').loc[x.landmark]
        for mode in ('map30','unique','mono'):
            for area in ('core','local'):
                y=u[mode+'_'+area].to_numpy()
                data.append(pd.DataFrame(dict(landmark=x.landmark,locus=x.locus,mode=mode,area=area,sample=q.key,age=q.age,
                           condition=q.condition,rep=q.rep,depth=idx[mode],pairs=y,cpm=y/idx[mode]*1.e6)))
    t=pd.concat(data,ignore_index=True)
    write(t,TAB/f'paper_site_samples_{lab}.tsv.gz')
    contrasts=t[t.area.eq('local')&t['mode'].eq('map30')].pivot(index='landmark',columns='sample',values='cpm')
    mat=contrasts.loc[x.landmark,meta.key].to_numpy()
    assert len(meta)%2==0
    a,b=np.split(mat,2,axis=1)
    x['mean_first']=a.mean(axis=1)
    x['mean_second']=b.mean(axis=1)
    x['log_change']=np.log2(.25+b).mean(axis=1)-np.log2(.25+a).mean(axis=1)
    x['all_higher']=b.min(axis=1)>a.max(axis=1)
    x['all_lower']=b.max(axis=1)<a.min(axis=1)
    if lab in ['adult','early']:
        fit=read(TAB/f'raw_{lab}_site_map30.tsv.gz')
        fields=['landmark','ctrl_total','mut_total','logFC','FDR','fdr_twofold','gain','loss','level','cutoff',
                'endpoint_fdr','below','above','uncertain','untested']
        t=fit[fields].rename(columns={'FDR':'me3_FDR'})
        x=x.merge(t,on='landmark',how='left',validate='1:1')
        assert x.ctrl_total.notna().equals(x.epi_ac)
        assert x.loc[x.candidate,'gain'].notna().all()
    write(x,TAB/f'paper_sites_{lab}.tsv')
    print(x[x.candidate][['locus','landmark','mean_first','mean_second','log_change','all_higher','all_lower']+
      (['logFC','me3_FDR','level','cutoff','below','uncertain'] if lab in ['adult','early'] else [])].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',choices=['generate','adult','early','me1','normal','ac','ub'])
    a=p.parse_args().label
    if a=='generate':generate()
    else:readouts(a)
