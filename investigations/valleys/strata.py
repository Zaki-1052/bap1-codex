# investigations/valleys/strata.py
"""Use only the held-out DNA pools to assess change across control-defined boundaries."""
from reference import *

CLASSES=['early_only','both','adult_only','outside']
CODES=['P12_ctrl','P12_mut','adult_ctrl','adult_mut','P12','adult','normal','mut_age','interaction']


def load():
    path=RING/'properties.parquet'
    assert hash_file(path)==read(OTHER/'property_manifest.tsv').sha256.item()
    x=pd.read_parquet(path,use_threads=False)
    m=pd.read_parquet(TAB/'assignments.parquet',use_threads=False)
    assert len(m)==len(x)*8
    positions=read(OTHER/'anchors.tsv.gz')
    np.testing.assert_array_equal(x.center,positions.center)
    return x,m


def choose(x):
    for panel in ['ub','ring']:
        a=x[x.panel==panel]
        for ac,label in [('all',a.selected),('active',a.ctrl_ac),('other',~a.ctrl_ac)]:
            g=a.ub_direction.eq('gain')
            r=a.ring_direction.eq('gain')
            below=a.ring_direction.eq('other')
            neg=a.ring_direction.eq('loss')
            sets=[('Ub_gain',g),('R_gain',r),('both',g&r),('Ub_gain_R_below',g&below),('Ub_gain_R_loss',g&neg),
                  ('R_gain_Ub_below',a.ub_direction.eq('other')&r),
                  ('R_gain_Ub_missing',a.ub_direction.eq('none')&r),
                  ('R_gain_cluster',r&a.gains_10000.gt(0)),('R_gain_single',r&a.gains_10000.eq(0)),
                  ('both_cluster',g&r&a.gains_10000.gt(0)),('both_single',g&r&a.gains_10000.eq(0)),
                  ('all',a.selected),('both_below',a.ub_direction.eq('other')&below)]
            for name,sel in sets:
                if (sel&label).any():
                    yield dict(panel=panel,activity=ac,group=name),a.index[sel&label].to_numpy()


def split_values(x,early,late):
    # Order in properties uses B1 and B2 for the P12 suffixes and the two adult batches.
    total=[];columns=[]
    for k in ['total','mc','hmc']:
        for region in ['core','flank']:
            c,d=[x[f'{region}_P12_{k}_B{3-early}_{s}'].to_numpy() for s in ['c','d']]
            a,b=[x[f'{region}_adult_{k}_B{3-late}_{s}'].to_numpy() for s in ['c','d']]
            total.extend([c,c+d,a,a+b,d,b,a-c,a+b-c-d,b-d])
            columns.extend([f'{region}_{k}_{u}' for u in CODES])
    return np.column_stack(total),columns


def strata(m,n,early,late,cut):
    q=[m[(m.source.eq(k))&(m.cut.eq(cut))].sort_values('i') for k in [f'P12_{early}',f'adult_{late}']]
    u,v=q
    for panel in q:np.testing.assert_array_equal(panel.i,np.arange(n))
    yield 'all','all',np.ones(n,bool)
    for region in ['low_region','umr','valley','canyon','long','dense_valley']:
        p=u[region].ge(0).to_numpy()
        a=v[region].ge(0).to_numpy()
        flags=[p&~a,p&a,~p&a,~p&~a]
        assert np.all(np.sum(flags,axis=0)==1)
        for name,t in zip(CLASSES,flags):yield region,name,t
        if region in ['valley','canyon','umr']:
            for timing,s,in_region in [('P12',u,p),('adult',v,a)]:
                dist=s['edge_'+region].to_numpy()
                for radius in [500,2000]:
                    tag=timing+'_'+str(radius)
                    hits=dist<=radius
                    yield region,tag+'_edge',hits
                    yield region,tag+'_inner',hits&in_region
                    yield region,tag+'_outer',hits&~in_region
                    yield region,tag+'_inside',~hits&in_region


def main():
    x,m=load()
    sets=list(choose(x))
    rows=[];out=[]
    for early,late,cut in product([1,2],[1,2],CUTS):
        v,columns=split_values(x,early,late)
        col={name:i for i,name in enumerate(columns)}
        assert np.isfinite(v).all()
        for layer,category,t in strata(m,len(x),early,late,cut):
            for group,ix in sets:
                idx=ix[t[ix]]
                n=len(idx)
                header=dict(**group,early=early,late=late,cut=cut,layer=layer,stratum=category,n=n,denom=len(ix),fraction=n/len(ix))
                if layer not in ['low_region','valley','all'] and group['group'] not in [
                          'both','R_gain','R_gain_cluster','R_gain_single','Ub_gain_R_below','all']:continue
                if not n:
                    rows.append(header)
                    continue
                z=v[idx]
                total=z[:,col['core_total_adult']]
                normal=z[:,col['core_total_normal']]
                mutant=z[:,col['core_total_mut_age']]
                result=dict(**header,normal_up5=int((normal>5).sum()),normal_down5=int((normal< -5).sum()),
                         mutant_up5=int((mutant>5).sum()),mutant_down5=int((mutant< -5).sum()),
                         down5=int((total< -5).sum()),up5=int((total>5).sum()),median=float(np.median(total)),
                         loss_mass=float(np.maximum(-total,0).sum()),gain_mass=float(np.maximum(total,0).sum()),
                         **dict(zip(columns,z.mean(0))))
                rows.append(result)
                if group['group'] in ['both','Ub_gain_R_below','R_gain','R_gain_cluster','R_gain_single'] and layer in ['low_region','valley','all']:
                    ch=x.chrom.to_numpy()[idx]
                    q=pd.Categorical(ch,categories=AUTO).codes
                    f=np.bincount(q,minlength=19)
                    d=np.bincount(q,weights=total,minlength=19)
                    for j,c in enumerate(AUTO):
                        out.append(dict(**header,chrom=c,n_chr=f[j],delta_sum=d[j]))
        print(early,late,cut,len(rows),flush=True)
    z=pd.DataFrame(rows)
    write(z,TAB/'strata.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(out),TAB/'strata_by_chrom.tsv.gz',float_format='%.10g')
    fields=['panel','activity','group','cut','layer','stratum']
    # Sensitivity over overlapping control assignments. The four estimates are not four replicates.
    a=z.groupby(fields,as_index=False).agg(n_min=('n','min'),n_max=('n','max'),n_avg=('n','mean'),denom=('denom','first'),
             fraction=('fraction','mean'),normal=('core_total_normal','mean'),mutant=('core_total_mut_age','mean'),
             P12=('core_total_P12','mean'),adult=('core_total_adult','mean'),interaction=('core_total_interaction','mean'),
             adult_low=('core_total_adult','min'),adult_high=('core_total_adult','max'),mc=('core_mc_adult','mean'),hmc=('core_hmc_adult','mean'),
             early_ctrl=('core_total_P12_ctrl','mean'),adult_ctrl=('core_total_adult_ctrl','mean'),
             flank=('flank_total_adult','mean'),loss=('loss_mass','mean'),gain=('gain_mass','mean'))
    write(a,TAB/'strata_summary.tsv.gz',float_format='%.10g')
    print(a.query("panel=='ub' and cut==30 and layer=='low_region' and group in ['both','Ub_gain_R_below'] and activity!='all'")[
        ['group','activity','stratum','n_min','n_max','denom','early_ctrl','adult_ctrl','normal','mutant','P12','adult','adult_low','adult_high']].round(2).to_string(index=False))


if __name__=='__main__':main()
