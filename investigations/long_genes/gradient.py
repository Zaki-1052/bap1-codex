# investigations/long_genes/gradient.py
"""Test 5'-to-3' imbalance on gene-specific introns in adult cerebellar nuclei."""
from evidence import *
from introns import bam_list
from scipy.stats import spearmanr

ENDS=[('main',[0,1,2],[7,8,9]),('interior',[1,2,3],[6,7,8]),('halves',list(range(5)),list(range(5,10))),
      ('outer_fifth',[0,1],[8,9])]
MINBP=5000


def frame():
    m=bam_list()
    labels=m.public_name.to_list()
    size=read(RNA/'adult_te_size_factors.tsv').set_index('sample').loc[labels]
    assert size.condition.str.lower().eq(m.condition.to_numpy()).all()
    q=read(TAB/'intron_pairs_sense.tsv.gz')
    genes=read(RNA/'salmon_adult_adjusted_genes.tsv').rename(columns={'gene_id_unversioned':'gid','gene_symbol':'name'})
    g=genes.set_index('gid').loc[q.gid.unique()].reset_index()
    g['length']=g.end-g.start
    ref=read(TAB/'lab100_genes.tsv.gz')
    names=['gid','panel','brd4_loss','etv1_loss','etv1_gain','changed_parent','main','d14_signal',
           'adult_share_diff','adult_hmc_diff','adult_mc_diff','adult_exons_diff','adult_ac_diff','adult_enh_diff']
    t=g.merge(ref[names],on='gid',how='left',validate='one_to_one')
    t['long']=t.length.ge(100000)
    assert t.panel[t.long].notna().all()
    t['eligible']=t['main'].eq(True)
    t['benchmark']=t.eligible&t.panel.eq('other')
    t["sensitivity"]=t.long&t.baseMean.ge(10)&t.log2FoldChange.notna()&t.changed_parent.eq(False)
    t['middle']=~t.long&t.baseMean.ge(10)&t.log2FoldChange.notna()
    assert g.gid.equals(t.gid)
    return m,size.size_factor.to_numpy(),t


def matrices(m,t,variant):
    counts=read(TAB/f'{variant}.tsv.gz')
    assert not counts.duplicated(['gid','decile']).any()
    assert set(counts.gid)==set(t.gid)
    full=pd.MultiIndex.from_product([t.gid,range(10)],names=['gid','decile'])
    x=counts.set_index(['gid','decile']).reindex(full)
    # Only genomic deciles with no eligible intronic sequence lack a row.
    # They contribute zero opportunity and zero fragments, never a methylation value.
    assert x.dropna(how='all').notna().all().all()
    y=x[m.public_name].fillna(0).to_numpy().reshape(len(t),10,len(m))
    n=x.length.fillna(0).to_numpy().reshape(len(t),10)
    assert (y[n==0]==0).all()
    return n,y


def group_masks(t):
    e=t.eligible
    main=t.benchmark
    down=t.log2FoldChange.le(-.5)
    up=t.log2FoldChange.ge(.5)
    q=t.padj.lt(.05)
    out={'all_long':e, 'secondary':main,'all_coding_RNA':t.sensitivity,'moderate_length':t.middle,
         'Brd':e&t.panel.eq('Brd'),'Etv':e&t.panel.eq('Etv'),'Etv_up':e&t.panel.eq('Etv_up'),
         'all_Brd':e&t.brd4_loss.eq(True),'all_Etv':e&t.etv1_loss.eq(True),
         'down_half':main&down,'up_half':main&up,'small':main&t.log2FoldChange.abs().lt(.1),
         'down_half_q':main&down&q,'up_half_q':main&up&q,
         'shorter_long':main&t.length.lt(200000),'huge':main&t.length.ge(400000)}
    for i,location in enumerate([.2,.8]):
        high=t.loc[main,'d14_signal'].quantile(location)
        out[['normal_low','normal_high'][i]]=main&(t.d14_signal.le(high) if i==0 else t.d14_signal.gt(high))
    for strand in ['+','-']:
        out['strand_'+strand]=e&t.strand.eq(strand)
    return {k:v.to_numpy(bool) for k,v in out.items()}


def assay(name,y,m):
    return Assay(name,'adult','adult','log2',m.public_name.to_list(),m.condition.eq('mut'),categories(m.age_days),y)


def calculate(m,t,size,n,y,entry,minimum,pc,variant,save_detail=False):
    label,first,last=entry
    defs=dict(ends=label,minimum=minimum,pseudocount=pc,variant=variant)
    cap=np.stack([n[:,r].sum(axis=1) for r in [first,last]],axis=1)
    a,b=[y[:,r].sum(axis=1) for r in [first,last]]
    means=np.stack([q.mean(axis=1) for q in [a,b]],axis=1)
    ok=np.all((cap>=MINBP)&(means>=minimum),axis=1)
    if pc==0:ok&=(a.min(axis=1)>0)&(b.min(axis=1)>0)
    # Size factors cancel exactly from the distal-minus-proximal log count.
    left=log2((a+pc)/size)
    right=log2((b+pc)/size)
    total=log2((y.sum(axis=1)+pc)/size)
    measures={k:assay(k,v,m) for k,v in [('first',left),('last',right),('ratio',right-left),('total',total)]}
    np.testing.assert_allclose((measures['last'].change-measures['first'].change)[ok],measures['ratio'].change[ok],atol=1.e-10)
    groups=group_masks(t)
    results=[]
    samples=[]
    for key,group in groups.items():
        selection=ok&group
        if selection.sum()<3:continue
        for name,s in measures.items():
            means1=s.matrix[selection].mean(axis=0)
            samples.append(pd.DataFrame(dict(panel=key,metric=name,sample=m.public_name,genotype=m.condition,score=means1,**defs)))
            stats=s.estimate(means1)
            values=s.change[selection]
            assert np.isclose(stats['estimate'],values.mean())
            results.append(dict(**defs,panel=key,metric=name,available=group.sum(),n=selection.sum(),**stats,
                     median=np.median(values),positive=np.sum(values>0),negative=np.sum(values<0)))
    for first_panel,last_panel in [('Brd','Etv'),('down_half','up_half'),('down_half','small'),('normal_high','normal_low'),
                                  ('huge','shorter_long'),('all_long','moderate_length')]:
        l=ok&groups[first_panel]
        r=ok&groups[last_panel]
        if min(l.sum(),r.sum())<3:continue
        for name,s in measures.items():
            value=s.matrix[l].mean(axis=0)-s.matrix[r].mean(axis=0)
            results.append(dict(**defs,panel=first_panel+'_minus_'+last_panel,metric=name,n=l.sum(),n_other=r.sum(),**s.estimate(value)))
    if save_detail:
        z=t.copy()
        z['bp_first']=cap[:,0];z['bp_last']=cap[:,1]
        z['mean_first']=means[:,0];z['mean_last']=means[:,1]
        z['measured']=ok
        for name,s in measures.items():z['intronic_'+name]=s.change
        write(z,TAB/'gradient_genes.tsv.gz',float_format='%.9g')
        d=z.loc[ok&z.benchmark].copy()
        v=d[['log2FoldChange','intronic_first','intronic_last','intronic_ratio','intronic_total',
             'adult_share_diff','adult_enh_diff','adult_ac_diff','length']].corr(method='spearman')
        print('direction correlations',len(d),v.round(3).to_string(),flush=True)
        write(v.rename_axis('measure').reset_index(),TAB/'gradient_ranks.tsv')
        extra=logs_per_decile(m,t,size,n,y,groups)
        write(extra,TAB/'gradient_deciles.tsv.gz',float_format='%.9g')
    return pd.DataFrame(results),pd.concat(samples,ignore_index=True)


def logs_per_decile(m,t,size,n,y,groups):
    # Triplet comparisons and this more restrictive all-decile analysis use different cohorts.
    keep=(n.min(axis=1)>=1000)&(y.mean(axis=2).min(axis=1)>=3)
    panels=[]
    for p,u in groups.items():
        mask=u&keep
        if mask.sum()<4:continue
        q=log2((y[mask]+.5)/size)
        profile=q.mean(axis=0)
        y0=profile[:3].mean(axis=0)
        for j,x in enumerate(profile):
            for k,score in [('raw',x),('minus5',x-y0)]:
                fits=assay(k,profile,m).estimate(score)
                panels.append(dict(panel=p,decile=j,n=mask.sum(),metric=k,**fits))
    return pd.DataFrame(panels)


def main():
    m,size,t=frame()
    rows=[]
    lib=[]
    for variant in ['intron_pairs_sense','intron_sense','intron_pairs_no_clip_or_insertion','intron_pairs_overlap']:
        n,y=matrices(m,t,variant)
        settings=[(ENDS[0],10,.5)]
        if variant=='intron_pairs_sense':
            settings.extend((entry,10,.5) for entry in ENDS[1:])
            settings.extend((ENDS[0],level,.5) for level in [3,25,50,100])
            settings.extend([(ENDS[0],10,0),(ENDS[0],10,2)])
        for spec,minimum,pc in settings:
            primary=variant=='intron_pairs_sense' and spec[0]=='main' and pc==.5 and minimum==10
            d,h=calculate(m,t,size,n,y,spec,minimum,pc,variant,save_detail=primary)
            if primary:
                print(d[d.metric.eq('ratio')][['panel','n','n_other','estimate','lo','hi']].round(4).to_string(index=False))
                print(d.pivot(index='panel',columns='metric',values='estimate').round(4).to_string())
            rows.append(d)
            lib.append(h)
    q=pd.concat(rows,ignore_index=True)
    write(q,TAB/'gradient_effects.tsv.gz',float_format='%.10g')
    write(pd.concat(lib,ignore_index=True),TAB/'gradient_libraries.tsv.gz',float_format='%.10g')
    print('sensitivity')
    print(q.loc[q.metric.eq('ratio')&q.panel.isin(['Brd_minus_Etv','down_half','all_long','Brd'])].pivot(
            index=['variant','ends','minimum','pseudocount'],columns='panel',values='estimate').round(4).to_string())

if __name__=='__main__':main()
