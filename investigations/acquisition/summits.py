# investigations/acquisition/summits.py
"""Discover whether the RING1B activation signal is near known promoters or developmental elements."""
from trajectory import *
from scipy.stats import t
from collections import defaultdict

VALLEY=R/'investigations/valleys/results'
REF=R/'investigations/lineage/results'
OTHER=R/'investigations/ring_dna/results'
REFAGES=['P04_progenitor','P04_diff','P04_mature','P07_progenitor','P07_diff','P07_mature','P14_diff','P14_mature','P63_mature']
MARK={'k4':'H3K4me3_late','atac':'ATAC_late','k27':'H3K27me3_late','ac':'H3K27ac_late',
      'ring':'ring','extra':'ring_extra','ac12':'H3K27ac_early','k27_12':'H3K27me3_early'}


def cre_table():
    x=read(REF/'cre_coordinates.tsv.gz',low_memory=False)
    s=read(W/'retained/lineage/samples.tsv')
    u=pd.read_parquet(W/'retained/lineage/gc_cpm.parquet',use_threads=False)
    np.testing.assert_array_equal(x.order,u.order)
    pairs=[]
    for r in REFAGES:
        a,kind=r.split('_')
        key={'progenitor':'GCP_postnatal','diff':'GC_diff_','mature':'GC_mature_'}[kind]
        rows=s[(s.Dev_stage==a)&s.Cell_type.str.startswith(key)&s.key_id.isin(u.columns)]
        assert len(rows)==2 and rows.Sex.nunique()==2
        for k,v in zip(rows.Sex,rows.key_id):x[r+'_'+k]=u[v]
        x[r]=u[rows.key_id].mean(axis=1)
        pairs.extend(rows.key_id)
    assert set(pairs)==set(u.columns)-{'order'}
    return x[x.clean].copy()


def nearest_cre(x,cre):
    # Reference candidate intervals span 501 bp. If two intervals overlap, use the nearest center.
    ids=np.zeros(len(x),int)
    distance=np.zeros(len(x),int)
    for c,i in x.groupby('chrom').indices.items():
        q=cre[cre.chrom==c].sort_values('center')
        p=x.center.to_numpy()[i]
        loc=q.center.to_numpy()
        k=loc.searchsorted(p)
        u=np.maximum(0,k-1);v=np.minimum(len(loc)-1,k)
        idx=np.where(np.abs(loc[u]-p)<=np.abs(loc[v]-p),u,v)
        ids[i]=q.index.to_numpy()[idx]
        distance[i]=np.abs(loc[idx]-p)
    use=cre.loc[ids].reset_index(drop=True)
    use['distance']=distance
    np.testing.assert_array_equal(np.abs(use.center.to_numpy()-x.center.to_numpy()),distance)
    subset=['peak','order','ref_type','gc_trajectory','global_cluster','distance',*[col for col in use
             if col.startswith(('P04_','P07_','P14_','P63_'))]]
    return use[subset].add_prefix('cre_')


def positions():
    labels=pd.read_parquet(TAB/'summit_context.parquet',use_threads=False)
    x=pd.read_parquet(W/'retained/ring_dna/properties.parquet',use_threads=False)
    ref=read(OTHER/'normal_features.tsv.gz')
    assert np.array_equal(labels.center,x.center) and np.array_equal(x.center,ref.center)
    h=pd.read_parquet(VALLEY/'chromatin_per_peak.parquet',use_threads=False)
    loc=x[x.panel.eq('ring')].set_index('row',drop=False)
    idx=pd.Series(x.index[x.panel.eq('ring')],index=loc.index).loc[h.row].values
    assert np.array_equal(x.center.iloc[idx],h.center)
    q=h[['panel','row','chrom','center','nearest_name','group','early','late','DNA',
          'ub_direction','ac_direction','atac_direction','me3_direction','ctrl_ac','young_ac']].copy()
    q['source_index']=idx
    for key,m in MARK.items():
        for field,tag in [('rate_change','d'),('rate_min_gap','sep'),('flank_change','f')]:
            q[key+'_'+tag]=h['unique_'+m+'_near_'+field]
    for key in ['cpg','gc','visible_500','near_adult_ub_d','near_P12_ub_d','near_adult_z_d','near_adult_zac_d',
                'near_adult_zub_d','near_adult_k36me2_d','near_adult_gst_d']:
        q[key]=x[key].values[idx]
    for key in ['P10','P14','P20','P21','P7','Laas','Zhao']:q[key]=ref[key].values[idx]
    for age,tag in [('P12','e'),('adult','a')]:
        split=q['early' if age=='P12' else 'late'].to_numpy()
        for mark in METRICS:
            for scope in ['c','d']:
                b=[x[f'core_{age}_{mark}_B{s}_{scope}'].to_numpy()[idx] for s in [1,2]]
                q[f'{tag}_{mark}_{scope}']=np.where(split==1,b[1],b[0])
    np.testing.assert_allclose(q.a_total_d,q.DNA)
    q['normal']=q.a_total_c-q.e_total_c
    q['interaction']=q.a_total_d-q.e_total_d
    q['mut_age']=q.normal+q.interaction
    z=labels.iloc[idx].drop(columns=['chrom','center','index','start','end']).reset_index(drop=True)
    z=z.rename(columns={'DNA':'DNA_repeat'})
    assert h.index.equals(pd.RangeIndex(len(h)))
    cre=nearest_cre(q,cre_table())
    out=pd.concat([q,z,cre],axis=1)
    assert out.columns.is_unique
    out['distal']=(out.any_tss>2000)&(out.island_unmasked>2000)&(out.island>2000)
    out['down5']=out.DNA.lt(-5)
    out['k4_positive']=out.k4_d.gt(0)
    out['k4_strict']=out.k4_sep.gt(0)
    out['atac_positive']=out.atac_d.gt(0)
    out['both_positive']=out.k4_positive&out.atac_positive
    out['joint']=out.k4_positive&out.atac_positive&out.down5
    out['atlas_overlap']=out.cre_distance.le(500)
    out['normal_ac_down']=out.Zhao.lt(0)
    out['island_overlap']=out.island_unmasked.eq(0)
    out.to_parquet(TAB/'ring_early_only.parquet',index=False,compression='zstd')
    return out


def summarize(q):
    records=[];tss=[]
    feature=['down5','k4_positive','k4_strict','atac_positive','both_positive','joint','distal','atlas_overlap',
             'normal_ac_down','island_overlap']
    marks=['k4','atac','ring','extra','ac','ac12','k27','k27_12']
    chem=['DNA','normal','interaction','mut_age','e_total_c','a_total_c','a_mc_d','a_hmc_d']
    other=['cpg','gc','visible_500','P10','P14','P20','Zhao','Laas','near_adult_ub_d','near_P12_ub_d',
           'near_adult_z_d','near_adult_zac_d','near_adult_zub_d','near_adult_k36me2_d','near_adult_gst_d']
    for (group,e,a),x in q.groupby(['group','early','late']):
        for k in ['gene_start','coding_start','transcript_start','refseq_start','curated_start','cage',
                  'cage_cerebellum','cage_young','cage_embryo','cage_late','any_tss','island','island_unmasked',
                  'exon','coding_body','all_body','repeats','SINE','LINE','LTR']:
            assert (x[k]>=0).all()
            tss.append(dict(group=group,early=e,late=a,feature=k,n=len(x),median_bp=np.median(x[k]),
                            **{f'within{w}':int((x[k]<=w).sum()) for w in [0,250,500,1000,2000,5000]}))
        for name,keep in [('all',x.row.notna()),('distal',x.distal),('inner',x.any_tss.le(500)),
                          ('over2kb',x.any_tss.gt(2000)),('over5kb',x.any_tss.gt(5000)),
                          ('no_exon',x.distal&x.exon.gt(500)),('intergenic',x.distal&x.all_body.gt(0)),
                          ('inside_gene',x.distal&x.all_body.eq(0)),('no_repeat',x.distal&x.repeats.gt(250)),
                          ('visible',x.distal&x.visible_500.gt(.8)),('atlas',x.atlas_overlap),
                          ('atlas_distal',x.atlas_overlap&x.distal),('no_atlas',~x.atlas_overlap),
                          ('k4_strict',x.k4_strict),('ub_gain',x.ub_direction.eq('gain'))]:
            r=x[keep]
            if not len(r):continue
            d=dict(group=group,early=e,late=a,subset=name,n=len(r),n_all=len(x),n_chr=r.chrom.nunique(),
                   cre_distinct=r.loc[r.atlas_overlap,'cre_order'].nunique())
            feat={f'n_{key}':int(r[key].sum()) for key in feature}
            cols=chem+other+[mark+'_'+s for mark in marks for s in ['d','f']]
            results=r[cols].mean().to_dict()
            assert np.isfinite(list(results.values())).all()
            atlas=r[r.atlas_overlap]
            y={col:atlas[col].mean() for col in r if col.startswith(('cre_P04_','cre_P07_','cre_P14_','cre_P63_'))}
            records.append(dict(**d,**feat,**results,**y))
    s=pd.DataFrame(records)
    write(s,TAB/'summit_groups.tsv',float_format='%.9g')
    write(pd.DataFrame(tss),TAB/'summit_distance.tsv')
    print(s.query("early==1 and late==1 and subset in ['all','distal','inner','no_exon','atlas','atlas_distal','no_atlas']")[
     ['group','subset','n','n_down5','n_k4_strict','n_both_positive','n_joint','n_atlas_overlap','DNA','k4_d','atac_d','Zhao',
      'cre_P07_progenitor','cre_P07_diff','cre_P14_diff','cre_P14_mature','cre_P63_mature']].round(2).to_string(index=False))


if __name__=='__main__':summarize(positions())
