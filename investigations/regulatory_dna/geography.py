# investigations/regulatory_dna/geography.py
"""Are different DNA trajectories compatible with similar H2AK119ub and regional states?"""
from match import *
import bioframe as bf

TAKEI=W/'retained/polycomb/takei'
FEATURES_SPATIAL=['n_rad_score','n_per_dist(um)','LaminB1','H2AK119u1','RING1B','H3K27me3','H3K4me3']
BASE=PRED+MOMENTS+SEQUENCE
UBS=['ub_c','ub_d','ub12_c','ub12_d']
UB_QUAD=[k+'_sq' for k in UBS]+['late_pair','early_pair']
VARS=['total_P12_ctrl','total_adult_ctrl','hmc_P12_ctrl','hmc_adult_ctrl','total_adult','total_P12',
      'total_interaction','mc_adult','hmc_adult','ac_d','ring_d','k4_d','atac_d',*UBS,
      'pct_positive','pct_high','T_lower5','T_higher5','M_lower5','M_higher5','H_lower5','H_higher5']


def geography(q):
    sources=[]
    x=q[['chrom','start']].copy()
    x['end']=x.start+500
    x['index_id']=x.index
    x['region200']=(x.start//200000)*200000
    x['block']=x.chrom.str[3:].astype('i8')*10**9+x.region200
    assert (x.end<=x.region200+200000).all()
    genes=read(OUT/'genes.tsv.gz')
    hit=bf.overlap(x,genes[genes.gene_type=='protein_coding'],how='inner',suffixes=('','_gene'))
    hit=hit[~hit.index_id.duplicated(keep=False)]
    inside=hit[(hit.start>=hit.start_gene)&(hit.end<=hit.end_gene)]
    x['gene']=inside.set_index('index_id').gene_id_gene
    mm=[]
    for j,name in enumerate(['both_replicates','replicate_1','replicate_2']):
        src=TAKEI/(name+'.parquet')
        cols=['chrom','start','end','cell_type','complete','spots',*FEATURES_SPATIAL]
        r=pd.read_parquet(src,columns=cols,use_threads=False)
        r=r[(r.cell_type=='Granule')&r.chrom.isin(AUTO)&r.complete].copy()
        assert r.start.mod(200000).eq(0).all() and (r.end-r.start).eq(200000).all()
        assert r.spots.min()>0 and not r.duplicated(['chrom','start']).any()
        focus=r.set_index(['chrom','start'])
        idx=pd.MultiIndex.from_arrays([x.chrom,x.region200],names=['chrom','start'])
        keys=[f'R{j}_'+k for k in FEATURES_SPATIAL]
        selected=focus[FEATURES_SPATIAL].reindex(idx).set_axis(x.index)
        x[keys]=selected
        sources.append(dict(name=name,n=len(r),complete=selected.notna().all(1).sum(),sha256=hash_file(src),
                            min_spots=r.spots.min(),max_spots=r.spots.max()))
        mm.extend(keys)
    write(pd.DataFrame(sources),TAB/'imaging_inputs.tsv')
    return x[['gene','block',*mm]],mm


def stages(x):
    base=np.ones(len(x),dtype=bool)
    ub=(x.ub_gain&~x.ub_loss).values
    location=UBS+UB_QUAD
    signal=BASE+location
    wt=signal+[k for k in CONTROL if k!='ub_c']
    normalized=wt+['atac_d']
    local=normalized+['k27_d','k36me2_d','z_d','me1_d']
    labels=strata(x,'normal')
    for tag,target in [('peaks',ub),('rise',ub&(x.ub_d.values>=.10)),('high',ub&(x.ub_d.values>=.25))]:
        for spec,variables in [('DNA',BASE),('Ub',signal),('WT',wt),('ATAC',normalized),('local',local)]:
            yield tag,spec,target,labels,variables
    for tag,key in [('same_gene','gene'),('same_200kb','block')]:
        same=x[key].notna().values
        for spec,variables in [('raw',[]),('DNA',BASE),('Ub',signal)]:
            yield tag,spec,same,x[key].values,variables
    geo=['R0_'+k for k in FEATURES_SPATIAL]
    for spec,variables in [('DNA',BASE),('Ub',signal),('normal3D',signal+geo+['adult_pc','P13_pc']),
                           ('regional',signal+geo+ac.REGION),('local',local+geo+ac.REGION)]:
        yield 'imaging',spec,base,labels,variables


def run():
    q=load()
    peak=pd.read_parquet(XFILE,columns=['chrom','start','ub_gain','ub_loss'],use_threads=False)
    pd.testing.assert_frame_equal(q[['chrom','start','ub_gain']],peak[['chrom','start','ub_gain']])
    q['ub_loss']=peak.ub_loss
    map_,imaging=geography(q)
    raw=defaultdict(list)
    coverage=[];assign=[];weak=[];profiles=[]
    for meta,t in assignments(q,'gain','quadratic'):
        case,comparison,_=contrasts(t)['KR_vs_Ac']
        z=t[case|comparison].join(map_,how='left')
        z['case']=case[case|comparison]
        z['pct_positive']=z.ub_d>0
        z['pct_high']=z.ub_d>=.25
        for h in UBS:z[h+'_sq']=z[h]**2
        z['late_pair']=z.ub_d*z.ub_c
        z['early_pair']=z.ub12_d*z.ub12_c
        for marker,k in [('T','total'),('M','mc'),('H','hmc')]:
            key=k+'_adult'
            z[marker+'_lower5']=z[key]<-5.-1.e-6
            z[marker+'_higher5']=z[key]>5.+1.e-6
        for tag,spec,sel,group,features in stages(z):
            label=dict(**meta,scope=tag,model=spec)
            metrics=VARS+(imaging+ac.REGION if tag=='imaging' else [])
            ok=sel&np.isfinite(z[list(set(metrics+features))].to_numpy(float)).all(1)
            x=z.loc[ok]
            cases=x.case.values
            groups=group[ok]
            try:w,diag=bal.fit(x[features].to_numpy(float),cases,groups)
            except (ValueError,ArithmeticError) as problem:
                weak.append(dict(**label,error=str(problem)))
                continue
            eligible={'case':int(cases.sum()),'other':int((~cases).sum())}
            cov=dict(**label,eligible_case=eligible['case'],eligible_other=eligible['other'],**diag)
            raw_response=x[metrics].to_numpy(float)
            y=ac.measurements(raw_response,w,x.chrom)
            for j,name in enumerate(['other','case','difference']):
                key=tag,spec,name
                raw[key].append((metrics,y[j]))
                row=dict(**label,arm=name,**dict(zip(metrics,y[j][0])))
                if j<2:
                    use=w[j]>0
                    assert np.all(x['case'].to_numpy()[use]==(j==1))
                    row.update(retained=int(use.sum()),bins=int(x.block[use].nunique()),genes=int(x.gene[use].nunique()),
                             weight_min=w[j,use].min(),weight_max=w[j].max())
                    for test in ['T_lower5','T_higher5','M_lower5','M_higher5','H_lower5','H_higher5']:
                        row['n_'+test]=int(x[test][use].sum())
                    if tag=='rise' and spec=='Ub':
                        part=pd.DataFrame(dict(**label,arm=name,site=x.index[use],weight=w[j,use],
                             chrom=x.chrom[use],start=x.start[use],ub_d=x.ub_d[use],ub_c=x.ub_c[use],
                             T=x.total_adult[use],H=x.hmc_adult[use],M=x.mc_adult[use]))
                        profiles.append(part)
                assign.append(row)
            coverage.append(cov)
        print(meta,len(coverage),len(weak),flush=True)
    result=[]
    for (tag,spec,arm),blocks in raw.items():
        if len(blocks)<8:continue
        names=blocks[0][0]
        assert all(x[0]==names for x in blocks)
        a=np.stack([q[1] for q in blocks])
        mean=a.mean(0)
        lo,hi=traj.margins(mean)
        for j,name in enumerate(names):
            result.append(dict(scope=tag,model=spec,arm=arm,endpoint=name,value=mean[0,j],lo=lo[j],hi=hi[j],
                         smallest=a[:,0,j].min(),largest=a[:,0,j].max()))
    out=pd.DataFrame(result)
    write(pd.DataFrame(coverage),TAB/'geography_support.tsv.gz')
    write(pd.DataFrame(weak,columns=[*DESIGN,'scope','model','error']),TAB/'geography_problems.tsv')
    write(pd.DataFrame(assign),TAB/'geography_screens.tsv.gz',float_format='%.11g')
    write(pd.concat(profiles,ignore_index=True),TAB/'upward_ub_weights.tsv.gz',float_format='%.11g')
    write(out,TAB/'geography.tsv.gz',float_format='%.11g')
    print(out.query("arm=='difference' and endpoint in ['total_P12_ctrl','total_adult_ctrl','ub_c','ub_d','total_adult','mc_adult','hmc_adult','total_interaction']").pivot(
            index=['scope','model'],columns='endpoint',values='value').round(4).to_string())
    print(pd.DataFrame(coverage).groupby(['scope','model'])[['ess_case','ess_control']].min().round(1).to_string())


if __name__=='__main__':run()
