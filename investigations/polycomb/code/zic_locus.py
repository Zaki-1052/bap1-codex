# investigations/polycomb/code/zic_locus.py
"""Fixed-coordinate locus profiles and the evidence behind putative Zic1/4 contacts."""
import os
from pathlib import Path

from anchors import *
from measure import gc_and_calls, binned_average
import h5py
import statsmodels.api as sm

REG='chr9'
LO,HI,STEP=90200000,92100000,1000
DEV=W/'retained/development'
DRES=R/'investigations/development/results'
CRES=R/'investigations/contacts/results'
LOOP_RESULTS=Path(os.environ.get('DIFFHIC_RESULTS', L/'hic/cool/diffhic/diffhic_troubleshoot/results'))
NAMES=['Zic1','Zic4','Gm29478','Gm28703','Gm31409','Gm28652','A730094K22Rik']
P7=read(TAB/'zic_regions_p7.tsv')
CENTERS={'PeakA':91405758,'PeakB':91409943,'ABC_90693':90693310,'PIF_91548':91548721}
GENE=read(TAB/'zic_region_genes.tsv').set_index('name')
for name in NAMES:CENTERS[name]=int(GENE.loc[name,'tss'])
# An additional peak of normal sense CAGE tags near this alternative Zic4 start.
CENTERS['Zic4_alt']=91368366

def frames():
    a=pd.DataFrame({'start':np.arange(LO,HI,STEP,dtype='int64')})
    tile=a.assign(region='tile',end=a.start+STEP)
    named=[]
    for name,c in CENTERS.items():
        for w in [500,2000]:named.append([name+'_'+str(w),c-w,c+w+1])
    named += [[r.region,r.start,r.end] for r in P7.itertuples(index=False)]
    named += [[name+'_gene',GENE.loc[name,'start'],GENE.loc[name,'end']] for name in NAMES]
    named += [['Reporters',90691147,90695995],['ABC_interval',90693060,90693560],['New_pair',91403758,91411944]]
    d=pd.concat([tile,pd.DataFrame(named,columns=['region','start','end'])],ignore_index=True)
    d.insert(0,'chrom',REG)
    d['center']=(d.start+d.end)//2
    d=clean(d)
    assert d.start.min()==LO and d.end.max()==HI
    return d

def effects(data):
    # Report pointwise 95% intervals, excluding ambiguous K36me2 pair and single proxy tracks.
    groups=LIB[LIB.role.eq('primary')]
    matrix=[]
    for (stage,mark),z in groups.groupby(['stage','mark']):
        if not set(z.condition)=={'ctrl','mut'}:continue
        order=z.sort_values(['condition','batch','replicate'])
        y=data[order.track].to_numpy()
        matrix.append((stage,mark,'log2(1+signal)',order.condition.to_numpy(),order.batch.to_numpy(),np.log2(y+1)))
    q=qc_samples()
    rates=cgrates(data)
    for stage,t in q.groupby('stage'):
        idx=q.index.isin(t.index)
        names=t.sample_id
        groups=t.sex.astype(str)
        if stage=='adult':groups=groups+'_'+names.str.endswith('-B2').astype(str)
        gt=t.condition.replace({'control':'ctrl','mutant':'mut'}).to_numpy()
        for feature,values in [('mc',rates[:,idx,0]),('hmc',rates[:,idx,1]),('sum',rates[:,idx,:].sum(axis=2))]:
            matrix.append((stage,feature,'fraction',gt,groups.to_numpy(),values))
    rows=[]
    for stage,mark,scale,gt,batch,y in matrix:
        is_mut=gt=='mut'
        assert is_mut.sum()==(~is_mut).sum() and is_mut.sum()>=2
        for k in np.unique(batch):assert is_mut[batch==k].sum()*2==(batch==k).sum()
        ids=pd.get_dummies(pd.Series(batch),dtype='float64').to_numpy()
        g=np.c_[ids,is_mut]
        for j,region in enumerate(data.region):
            if np.isnan(y[j]).all():continue
            assert np.isfinite(y[j]).all()
            c,m=y[j,~is_mut],y[j,is_mut]
            delta=m.mean()-c.mean()
            if ids.shape[1]==1:
                a=np.array([t.var(ddof=1)/len(t) for t in [c,m]])
                df=a.sum()**2/np.sum((a**2)/(len(c)-1)) if a.sum()>0 else np.nan
                lo,hi=delta+np.array([-1,1])*np.sqrt(a.sum())*st.t.ppf(.975,df)
            else:
                model=sm.OLS(y[j],g).fit()
                np.testing.assert_allclose(delta,model.params[-1],rtol=1e-4,atol=2e-6)
                lo,hi=model.conf_int()[-1]
            rows.append((region,stage,mark,scale,len(c),len(np.unique(batch)),c.mean(),m.mean(),delta,lo,hi,(m[:,None]<c).sum(),(m[:,None]>c).sum(),data.ncg.iat[j]))
    return pd.DataFrame(rows,columns=['region','stage','mark','units','n_per_group','strata','control','mutant','effect','low','high','lt','gt','ncg'])

def summarize_profiles():
    z=frames()
    d={}
    for r in LIB.itertuples(index=False):
        with h5py.File(S/(r.track+'.h5'),'r') as f:
            assert f.attrs['track']==r.track
            vals=f[REG][LO//50:HI//50]
        assert len(vals)==(HI-LO)//50
        assert np.isfinite(vals).all() and vals.min()>=0
        d[r.track]=binned_average(vals,z.start.to_numpy()-LO,z.end.to_numpy()-LO)
    n,common,rate=gc_and_calls(REG,z.start.to_numpy(),z.end.to_numpy())
    z['nref']=n;z['ncg']=common
    raw=pd.concat([z,pd.DataFrame(d),pd.DataFrame(rate.reshape(len(z),-1),columns=ecolumns())],axis=1)
    assert np.isnan(raw[ecolumns()].to_numpy()).all(axis=1).tolist()==(z.ncg==0).to_list()
    d=pd.concat([z,summarize(raw),cgsummary(raw)],axis=1)
    for key,idx in [('PeakA',1912),('PeakB',2858)]:
        match=raw[raw.region.eq(key+'_2000')]
        t=fetch('ub','local').set_index('row').loc[idx]
        assert match.start.iat[0]==t.start and match.end.iat[0]==t.end
        cols=list(LIB.track)+ecolumns()
        np.testing.assert_allclose(match[cols].to_numpy()[0],t[cols].to_numpy(float),rtol=2e-6,atol=1e-6)
    print('independent locus profile extraction agrees with shared measurements at both newly marked summits')
    for age in ['P13','adult']:
        pc=read(OUT/f'{age}_pc1.tsv.gz')
        pc=pc[pc.chrom.eq(REG)&pc.start.ge(LO)&pc.end.le(HI)].copy()
        write(pc,TAB/f'zic_pc1_{age}.tsv')
    write(raw,TAB/'zic_tracks.tsv.gz')
    write(d,TAB/'zic_profiles.tsv.gz')
    test=effects(raw[raw.region.ne('tile')].reset_index(drop=True))
    write(test,TAB/'zic_effects.tsv.gz')
    print(d[d.region.str.endswith('2000')|d.region.str.startswith('P7_')][['region','clean','ncg','e_ub_d','ub_d','e_ac_d','ac_d','e_me3_d','me3_d','atac_d','ring_d','k36me2_d','k36me3_d','sum_d']].round(3).to_string(index=False))

def localized(d):
    return d[d.chrom.eq(REG)&d.start.lt(HI)&d.end.gt(LO)].copy()

def atlas():
    root=W/'retained/lineage'
    d=pd.read_parquet(root/'loci/anchors.parquet',use_threads=False)
    y=pd.read_parquet(root/'gc_cpm.parquet',use_threads=False)
    assert d.order.is_unique and d.order.equals(y.order)
    z=localized(d)
    r=y.set_index('order').loc[z.order].reset_index(drop=True)
    assert np.isfinite(r.to_numpy()).all()
    classes=sorted(set(k.split(':')[1] for k in r.columns))
    for state in classes:r[state]=r[[k for k in r.columns if k.endswith(':'+state)]].mean(axis=1)
    full=pd.concat([z.reset_index(drop=True),r],axis=1)
    write(full,TAB/'zic_gc_atlas.tsv.gz')
    frank=localized(read(DRES/'frank_sites.tsv.gz'))
    write(frank,TAB/'zic_frank.tsv.gz')
    minto=localized(read(DRES/'zic_anchors.tsv.gz'))
    write(minto,TAB/'zic_minto.tsv.gz')
    sites=[]
    for label,p in CENTERS.items():
        for panel,a in [('atlas',full),('Frank',frank),('Minto',minto)]:
            j=a.center.sub(p).abs().idxmin()
            nearest=a.loc[j]
            hit=a.start.le(p)&a.end.gt(p)
            sites.append([label,p,panel,hit.sum(),nearest.start,nearest.end,nearest.center-p,nearest.get('target',''),nearest.get('ref_type',''),nearest.get('zic_class',''),nearest.get('ac_class',''),nearest.get('dhs_class','')])
    track=pd.DataFrame(sites,columns=['region','center','panel','hits','nearest_start','nearest_end','signed_distance_to_nearest_center','predicted_target','cell_state','zic_class','ac_class','dhs_class'])
    write(track,TAB/'zic_external_nearest.tsv')
    print('atlas/Frank/Minto rows',len(full),len(frank),len(minto))
    print(track[track.region.isin(['PeakA','PeakB','Gm28703','ABC_90693','PIF_91548'])].to_string(index=False))
    for key in ['ring','ub','ac','me3','atac']:
        a=localized(read(OUT/f'{key}.tsv.gz'))
        write(a,TAB/f'zic_peaks_{key}.tsv')
    for key in ('epi_me3','epi_me3_mut','P12_me3','epi_ac','epi_ac_mut','P12_ac'):
        b=localized(bed(PATHS[key]))
        write(b,TAB/f'zic_{key}.tsv')

def expanded(c):
    x=c.str.extract(r'^([^:]+):(\d+)-(\d+)$')
    assert x.notna().all().all()
    return x[0],x[1].astype('int64'),x[2].astype('int64')

def loop_features(d):
    assert d.chr1.eq(REG).all() and d.chr2.eq(REG).all()
    out=[]
    intervals={k:(v,v+1) for k,v in CENTERS.items()}
    intervals.update({r.region:(r.start,r.end) for r in P7.itertuples()})
    intervals['Zic_baits']=(91353294,91366667)
    intervals['PIF1_reporters']=(90691147,90695995)
    for side in ['1','2']:
        a,b=d['start'+side],d['end'+side]
        vals=[]
        for name,(l,h) in intervals.items():vals.append(np.where(a.lt(h)&b.gt(l),name+',',''))
        label=pd.Series([''.join(g).strip(',') for g in zip(*vals)],index=d.index)
        d['hits'+side]=label
    q=d[(d.hits1!='')&(d.hits2!='')].copy()
    q['has_Zic_TSS']=q.hits1.str.contains(r'\bZic[14]\b')|q.hits2.str.contains(r'\bZic[14]\b')
    return q

def loops():
    t=read(DEV/'minto_4_0.tsv.gz',usecols=['Loop id','Anchor 1','Anchor 2']).dropna().drop_duplicates().reset_index(drop=True)
    print('Minto loop keys',len(t),t['Loop id'].nunique())
    for i in ['1','2']:
        t['chr'+i],t['start'+i],t['end'+i]=expanded(t['Anchor '+i])
        print('widths',i,(t['end'+i]-t['start'+i]).value_counts().head())
    t=t[t.chr1.eq(REG)&t.chr2.eq(REG)]
    m=loop_features(t.copy())
    write(m,TAB/'zic_minto_loops.tsv')
    # The lab moved this directory after the first analysis. Match the
    # unannotated inputs to the contact study by exact filename and digest.
    files=read(CRES/'map_files.tsv')
    rows=[];inputs=[]
    for age in ['P13','adult']:
        ref=LOOP_RESULTS/f'diffhic_3x3_loops_{age}.tsv'
        prior=files[files.path.map(lambda f:Path(f).name).eq(ref.name)]
        if len(prior)!=1:
            raise ValueError(f'Expected exactly one contact source for {ref.name}')
        digest=hash_file(ref)
        if digest!=prior.sha256.item() or ref.stat().st_size!=prior.bytes.item():
            raise ValueError(f'Contact source differs from recorded {ref.name}')
        inputs.append(dict(age=age,source=ref,recorded_path=prior.path.item(),
                           bytes=ref.stat().st_size,sha256=digest))
        print('Verified unannotated loop source',age,ref,digest,flush=True)
        y=read(ref)
        x=y[y.chr1.eq(REG)&y.chr2.eq(REG)].copy()
        anchors=['chr1','start1','end1','chr2','start2','end2']
        for res in [5,10,25]:
            q=read(W/f'retained/contacts/loops_{age}_{res}kb.tsv.gz')
            z=y[y.resolution.eq(res*1000)].reset_index(drop=True)
            assert q[anchors].equals(z[anchors])
        a=loop_features(x)
        rows.append(a.assign(age=age))
        print(age,'tested loops with named intervals on both sides',len(a),'overlap TSS',a.has_Zic_TSS.sum())
    lab=pd.concat(rows,ignore_index=True)
    write(lab,TAB/'zic_lab_loops.tsv')
    write(pd.DataFrame(inputs),TAB/'zic_loop_inputs.tsv')
    print(lab[lab.has_Zic_TSS|lab.hits1.str.contains('Peak')|lab.hits2.str.contains('Peak')][['age','start1','start2','resolution','logFC','FDR','hits1','hits2']].round(4).to_string(index=False))

def abc():
    x=read(M/'abc/results/delta_abc_all_pairs.tsv')
    q=x[x.TargetGene.isin(NAMES)].copy()
    restored=read(CRES/'abc_restored_pairs.tsv.gz')
    index=['chr','start','end','TargetGene']
    reinstate=restored[index+['reinstated_condition','dABC_fixed','dAC_fixed']]
    y=q.merge(reinstate,on=index,how='left',validate='one_to_one')
    print('ABC',len(y),'reinstated',y.reinstated_condition.notna().sum())
    y['named']=y.apply(lambda v:','.join(k for k,p in CENTERS.items() if v['chr']==REG and v.start<=p<v.end),axis=1)
    for r in P7.itertuples(index=False):
        y[r.region]=y.chr.eq(REG)&y.start.lt(r.end)&y.end.gt(r.start)
    write(y,TAB/'zic_abc.tsv')
    coarse=y[y.TargetGene.isin(['Zic1','Zic4'])]
    assert coarse.reinstated_condition.isna().all() and (coarse[['activity_base_WT','activity_base_KO']]>0).all().all()
    assert np.allclose(coarse['ABC.Score_KO']-coarse['ABC.Score_WT'],coarse.delta_ABC,atol=2e-6)
    rows=[]
    for gene,g in coarse.groupby('TargetGene'):
        for name,sel in [(r.region,g[r.region]) for r in P7.itertuples(index=False)]+[('promoter_25kb',g.distance.lt(25000)),('total',g.distance.notna())]:
            z=g[sel]
            if len(z)==0:continue
            a0,a1=z.activity_base_WT,z.activity_base_KO
            c0,c1=z.hic_contact_pl_scaled_adj_WT,z.hic_contact_pl_scaled_adj_KO
            dn=((a1-a0)*(c1+c0)*.5).sum()
            dc=((c1-c0)*(a1+a0)*.5).sum()
            d=(z['ABC.Score.Numerator_KO']-z['ABC.Score.Numerator_WT']).sum()
            rows.append([gene,name,len(z),z['ABC.Score_WT'].sum(),z['ABC.Score_KO'].sum(),z.delta_ABC.sum(),d,dn,dc,d-(dn+dc)])
    z=pd.DataFrame(rows,columns=['gene','region','n','ctrl','mut','diff','delta_numerator','activity_component','contact_component','rounding'])
    write(z,TAB/'zic_abc_by_region.tsv')
    print(z.round(4).to_string(index=False))
    assert z['rounding'].abs().max()<1e-3

if __name__=='__main__':
    import sys
    cmd={'profiles':summarize_profiles,'atlas':atlas,'loops':loops,'abc':abc}
    cmd[sys.argv[1]]()
