# investigations/acquisition/integration.py
"""Join aligned independent reference and local profile measurements to the age-selected panel."""
from tiles import *
from stratified import fit
from trajectory import margins,age_indices
from validate_external import CHECK,prepared

SEQUENCE=['log_n','log_nref','gc','visible','log_tss','log_cgi','exon_bp','coding_body_bp','repeats_bp']
HE7=['W7','T7']
HE79=['W79','T79']
ACTIVE=['d4','d8','d14','P7','P60']
ATLAS=['cre_P04_progenitor','cre_P07_diff','cre_P07_mature','cre_P14_diff','cre_P14_mature','cre_P63_mature']
PRIOR=['ac12_c','k27_12_c','ub12_c','k4_12_ref']
CONTROL=['k4_c','ac_c','ring_c','atac_c','k27_c','ub_c','k36me2_c','z_c','me1_c']
CHANGES=['k4_d','ac_d','ring_d','atac_d','k27_d','ub_d','k36me2_d','z_d','me1_d']
REGION=['adult_pc','adult_pc_d','P13_pc','P13_pc_d','cov_log','cov_change']
READOUT=['total_P12_ctrl','total_adult_ctrl','hmc_adult_ctrl','total_P12_mut','total_adult_mut','hmc_adult_mut',
         'total_P12','total_adult','total_normal','total_mut_age','total_interaction','hmc_adult','mc_adult',
         'mc_interaction','hmc_interaction','hmc_normal','mc_normal']
COVS=[*SEQUENCE,*HE7,*HE79,*ACTIVE,*PRIOR,*CONTROL,*CHANGES,'ac12_d','k27_12_d','ub12_d']


def panel():
    expected=read(TAB/'panel_files.tsv').set_index('file')
    for name in ['panel','panel_cre']:
        p=KEEP/(name+'.parquet')
        assert hash_file(p)==expected.loc[p.name,'sha256']
    x=pd.read_parquet(KEEP/'panel.parquet',use_threads=False)
    columns=['chrom','start','end','center']
    parts=[x]
    for key in ['regional','lab','frank','zhao']:
        f=KEEP/f'{key}_covariates.parquet'
        d=pd.read_parquet(f,use_threads=False)
        assert x[columns].equals(d[columns]) and d.columns.is_unique
        parts.append(d.drop(columns=columns))
        print(key,hash_file(f),flush=True)
    cre=pd.read_parquet(KEEP/'panel_cre.parquet',use_threads=False)
    assert len(cre)==len(x)
    pub=pd.read_parquet(TAB/'windows.parquet',columns=['cre_order','cre_distance'],use_threads=False)
    assert np.array_equal(cre.cre_order,pub.cre_order) and np.array_equal(cre.cre_distance,pub.cre_distance)
    parts.append(cre)
    records=read(CHECK)
    me1=read(TAB/'profiles_me1.tsv').set_index('chrom')
    outside=[];signal=[]
    for c,i in x.groupby('chrom',sort=False).indices.items():
        v=x.start.to_numpy()[i]
        p=KEEP/'tiles'/me1.loc[c,'file']
        assert hash_file(p)==me1.loc[c,'sha256']
        d=pd.read_parquet(p,use_threads=False).set_index('start').loc[v]
        assert d.chrom.eq(c).all()
        signal.append(d.drop(columns='chrom').set_axis(i))
        h=prepared(c,'tiles','he3',records).set_index('start').loc[v]
        assert h.chrom.eq(c).all()
        cols={'external_n':h.n.to_numpy()}
        for tag in HE7+HE79:cols[tag]=h[[tag+'_1',tag+'_2']].mean(1,skipna=False).to_numpy()
        outside.append(pd.DataFrame(cols,index=i))
    parts.extend([pd.concat(v).sort_index() for v in [outside,signal]])
    assert all(v.index.equals(x.index) for v in parts)
    z=pd.concat(parts,axis=1)
    assert z.columns.is_unique
    return z


def recode(z):
    a={}
    a['log_n']=np.log2(z.n)
    a['log_nref']=np.log2(z.nref)
    a['log_tss']=np.log2(1.+z.any_tss)
    a['log_cgi']=np.log2(1.+z.island_unmasked)
    a['atlas_member']=z.cre_distance<=500
    for label in ['d4','d8','d14']:a[label]=np.log2(.05+z['normal_'+label+'_near'])
    for age in ['P7','P60']:a[age]=np.log2(.1+(z[f'Frank_{age}_1_near']+z[f'Frank_{age}_2_near'])/2)
    for mark in ['ub','k36me2','z','zac','zub','gst']:
        for tag,name in [('ctrl','c'),('d','d')]:a[mark+'_'+name]=z[f'lab_adult_{mark}_near_{tag}']
    a['ub12_c']=z.lab_P12_ub_near_ctrl
    a['ub12_d']=z.lab_P12_ub_near_d
    a['k4_12_ref']=z.lab_P12_k4_near_ctrl
    for k in ATLAS:z[k]=np.log2(z[k]+.25).where(a['atlas_member'])
    assert not set(z.columns)&set(a)
    out=pd.concat([z,pd.DataFrame(a)],axis=1)
    assert set([*COVS,*ATLAS,*REGION])<=set(out)
    return out


def profile_arms(t,e,a,sex):
    _,ids=age_indices(e,a)
    idx=ids[:,0 if sex=='F' else 1]
    out={}
    for mark in METRICS:
        early,start,late,end=t[[f'{mark}{i}' for i in idx]].to_numpy(float).T
        vector=[early,start,late,end,start-early,end-late,late-early,end-start,(end-late)-(start-early)]
        labels=['P12_ctrl','P12_mut','adult_ctrl','adult_mut','P12','adult','normal','mut_age','interaction']
        out.update({mark+'_'+k:y for k,y in zip(labels,vector)})
    return pd.DataFrame(out)


def specs():
    # Shared support is kept constant across every model in a panel.
    first=SEQUENCE+HE7+HE79
    age=first+ACTIVE
    earlier=age+PRIOR
    return {'strata':[],'location':SEQUENCE,'young_adult':SEQUENCE+HE7,'both_ages':first,'normal':age,
            'early':earlier,'control':earlier+CONTROL,'H2A':earlier+CONTROL+['ub_d','k27_d','ring_d'],
            'active_changes':earlier+CONTROL+['k4_d','ac_d','atac_d'],
            'all_changes':earlier+CONTROL+CHANGES,
            'both_times':earlier+CONTROL+CHANGES+['ub12_d','ac12_d','k27_12_d']}


def variables(z,study):
    required=[*COVS]
    names=specs()
    if study=='atlas':
        required.extend(ATLAS)
        names={'strata':[],'early':names['early'],'with_atlas':names['early']+ATLAS,
               'all_changes':names['all_changes']+ATLAS}
    if study=='region':
        required.extend(REGION)
        names={'strata':[],'control':names['control'],'all_changes':names['all_changes'],
               'plus_region':names['all_changes']+REGION}
    valid=np.isfinite(z[required].to_numpy(float)).all(1)&(z.external_n>=3)
    return valid,names,required


def measurements(y,w,chrom):
    idx=pd.Categorical(chrom,categories=AUTO).codes
    assert idx.min()>=0
    out=[]
    for a in w:
        m=a@y
        counts=np.bincount(idx,weights=a,minlength=19)
        sums=np.column_stack([np.bincount(idx,weights=t*a,minlength=19) for t in y.T])
        assert counts.max()<1
        out.append(np.vstack([m,(m-sums)/(1.-counts[:,None])]))
    return [out[0],out[1],out[1]-out[0]]


def report(x):
    weights=pd.read_parquet(TAB/'age_weights.parquet',use_threads=False)
    out={};diagnostics=[];per=[];assigned=[]
    key=pd.MultiIndex.from_frame(x[['chrom','start']])
    for (e,a,sex),q in weights.query('wide').groupby(['early','late','held_sex']):
        loc=key.get_indexer(pd.MultiIndex.from_frame(q[['chrom','start']]))
        assert loc.min()>=0 and len(np.unique(loc))==len(q)
        frame=x.iloc[loc].reset_index(drop=True)
        assert np.array_equal(q.arm.eq('loss'),frame[f'loss{e}{a}'])
        label=q.arm.eq('loss').to_numpy()
        obs=profile_arms(frame,e,a,sex)
        for study in ['common','atlas','region']:
            use,models,required=variables(frame,study)
            i=np.flatnonzero(use)
            l=label[i]
            stratum=q.stratum.values[i]
            z=frame.iloc[i]
            vals=pd.concat([obs[READOUT],frame[required]],axis=1).iloc[i].to_numpy(float)
            assert np.isfinite(vals).all()
            for model,controls in models.items():
                t=monotonic()
                w,diag=fit(z[controls].to_numpy(float),l,stratum)
                meta=dict(study=study,model=model,early=e,late=a,held_sex=sex)
                diagnostics.append({**meta,**diag})
                rows=measurements(vals,w,z.chrom)
                for name,record in zip(['gain','loss','difference'],rows):
                    fields=READOUT+required
                    code=(study,model,name)
                    out.setdefault(code,[]).append(record)
                    per.append(dict(**meta,group=name,**dict(zip(fields,record[0]))))
                if study=='common' and model in ['strata','both_ages','control','all_changes']:
                    assigned.append(pd.DataFrame(dict(**meta,id=loc[i],loss=l,weight=w.sum(0))))
                print(e,a,sex,study,model,round(diag['ess_case']),round(diag['ess_control']),diag['status'],
                      round(rows[-1][0,READOUT.index('total_adult')],3),round(monotonic()-t,1),flush=True)
    write(pd.DataFrame(diagnostics),TAB/'history_support.tsv',float_format='%.10g')
    write(pd.DataFrame(per),TAB/'history_by_pool.tsv.gz',float_format='%.10g')
    joint=pd.concat(assigned,ignore_index=True)
    joint.to_parquet(KEEP/'conditional_weights.parquet',compression='zstd',index=False)
    summary=[]
    for (study,model,name),items in out.items():
        assert len(items)==8
        q=np.stack(items)
        mean=q.mean(0)
        low,high=margins(mean)
        for i,k in enumerate(READOUT+variables(x.iloc[:3],study)[2]):
            summary.append(dict(study=study,model=model,group=name,measure=k,
                     value=mean[0,i],lo=low[i],hi=high[i],smallest=q[:,0,i].min(),largest=q[:,0,i].max()))
    fin=pd.DataFrame(summary)
    write(fin,TAB/'history_adjustments.tsv.gz',float_format='%.10g')
    show=fin.query("group=='difference' and measure in ['total_normal','total_adult_ctrl','hmc_adult_ctrl','total_adult',"
                   "'total_interaction','hmc_adult','mc_adult','ac_d','ub_d','atac_d']")
    print(show.pivot(index=['study','model'],columns='measure',values='value').round(3).to_string())


def main():
    x=recode(panel())
    dest=KEEP/'full_panel.parquet'
    x.to_parquet(dest,index=False,compression='zstd')
    print(x.shape,hash_file(dest),flush=True)
    report(x)


if __name__=='__main__':main()
