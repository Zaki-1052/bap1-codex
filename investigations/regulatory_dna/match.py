# investigations/regulatory_dna/match.py
"""Reweight normal gain or loss sites on the other pools' normal profiles."""
from screen import *
from scipy.stats import t as student

GROUPS=['KR_vs_Ac','K_in_R','K_no_R','R_in_K','R_no_K','Ac_all','Ac_alone','ATAC_all']
AMBIG=['ub_gain','ring_gain','distal','flag_k4','flag_ring','flag_ac_loss','flag_atac']
ASSESS=['total_P12_ctrl','total_adult_ctrl','hmc_P12_ctrl','hmc_adult_ctrl']
BINS=['pred_p12','pred_adult','pred_p12h','pred_adulth']
COV=SCREEN+PRED+SEQUENCE+NORM+CONTROL+RESPONSE+AMBIG
READ=OBS+['adult_down5','adult_up5','interaction_down5','interaction_up5']


def contrasts(t):
    a=t.flag_k4.to_numpy()
    b=t.flag_ring.to_numpy()
    c=t.flag_ac_loss.to_numpy()
    d=t.flag_atac.to_numpy()
    return {
        'KR_vs_Ac':(a&b&~c,c&~(a&b),['k4','ring','ac']),
        'K_in_R':(a&b,~a&b,['k4']),
        'K_no_R':(a&~b,~a&~b,['k4']),
        'R_in_K':(a&b,a&~b,['ring']),
        'R_no_K':(~a&b,~a&~b,['ring']),
        'Ac_all':(c,~c,['ac']),
        'Ac_alone':(c&~a&~b,~c&~a&~b,['ac']),
        'ATAC_all':(d,~d,['atac'])
    }


def combinations(omit,mode):
    common=PRED+MOMENTS+SEQUENCE
    before=common+NORM
    state=before+CONTROL
    change=[v for v in RESPONSE if v not in [k+'_d' for k in omit]]
    active=[k for k in ['atac_d','ac_d','k4_d'] if k in change]
    if mode=='core':
        return {'raw':([],'none'),'screen':(SCREEN+SEQUENCE,'screen'),
                'calibrated':(common,'normal'),'fine':(common,'fine')}
    if mode=='atlas':
        return {'covered':([],'none'),'calibrated':(common,'normal'),
                'before':(before+ac.PRIOR,'normal'),
                'with_atlas':(before+ac.PRIOR+ac.ATLAS,'normal'),
                'full':(state+change+ac.ATLAS,'normal')}
    if mode=='regional':
        return {'covered':([],'none'),'calibrated':(common,'normal'),
                'full':(state+change,'normal'),'region':(state+change+ac.REGION,'normal')}
    assert mode=='common'
    return {'covered':([],'none'),'calibrated':(common,'normal'),
            'He':(common+ac.HE7+ac.HE79,'normal'),
            'activity':(common+ac.ACTIVE,'normal'),
            'normal':(before,'normal'),
            'prior':(before+ac.PRIOR,'normal'),
            'control':(state,'normal'),
            'ub':(state+['ub_d','ub12_d'],'normal'),
            'active':(state+['ub_d','ub12_d']+active,'normal'),
            'full':(state+change,'normal')}


def subset(t,mode):
    if mode=='core':
        cols=list(set(COV)-set(NORM))
        flag=np.ones(len(t),bool)
    else:
        cols=COV.copy()
        if mode=='atlas':cols+=ac.ATLAS
        if mode=='regional':cols+=ac.REGION
        flag=t.external_n.ge(3).values
    valid=np.isfinite(t[cols].to_numpy(float)).all(1)
    if mode=='core':assert valid.all()
    return valid&flag, [k for k in COV if k in cols]+[k for k in cols if k not in COV]


def strata(t,rule):
    if rule=='none':return np.zeros(len(t),int)
    # Equal mass across arms for the full joint T,H state at both ages.
    keys=t[SCREEN if rule=='screen' else PRED].to_numpy(float)
    width=np.array([10,10,5,5]) if rule!='fine' else np.array([5,5,5,5])
    groups=np.floor(keys/width).astype('i4')
    return np.unique(groups,axis=0,return_inverse=True)[1]


def evaluate(t,info,mode,group,control,record,prefix,fields):
    case,comparison,omit=control
    assert not np.any(case&comparison)
    valid,covs=subset(t,mode)
    choice=valid&(case|comparison)
    arm=case[choice]
    n=arm.sum()
    u=t[choice]
    data=u[OBS].copy()
    for key in ['adult','interaction']:
        effect=u['total_'+key].to_numpy()
        for opt,sign in [('up',1),('down',-1)]:
            data[key+'_'+opt+'5']=(effect*sign>5.+1.e-6)
    response=np.column_stack([data[READ].to_numpy(float),u[covs].to_numpy(float)])
    assert np.isfinite(response).all()
    fields.setdefault(mode,READ+covs)
    assert fields[mode]==READ+covs
    defined=combinations(omit,mode)
    bins={v:strata(u,v) for v in set(h for k,h in defined.values())}
    detail=dict(**info,mode=mode,contrast=group)
    for method,(vars0,rules) in defined.items():
        assert all(d+'_d' not in vars0 for d in omit)
        meta=dict(**detail,model=method)
        if min(n,len(u)-n)<10:
            record['problems'].append(dict(**meta,message='too few regions',n_case=n,n_other=len(u)-n))
            continue
        try:
            w,diag=bal.fit(u[vars0].to_numpy(float),arm,bins[rules])
        except (ArithmeticError,ValueError) as exc:
            if mode=='core' and info['direction']=='gain':raise
            record['problems'].append(dict(**meta,message=str(exc),n_case=n,n_other=len(u)-n))
            continue
        record['support'].append(dict(**meta,all_case=case.sum(),all_other=comparison.sum(),incl_case=n,
                 incl_other=len(u)-n,rule=rules,**diag))
        if diag['status']!='supported':print('Caution',meta,diag['status'],round(diag['ess_case']),round(diag['ess_control']),flush=True)
        if min(1-np.bincount(pd.Categorical(u.chrom,categories=AUTO).codes,weights=q,minlength=19).max() for q in w)<1.e-5:
            record['problems'].append(dict(**meta,message='effective single chromosome',n_case=n,n_other=len(u)-n))
            continue
        results=ac.measurements(response,w,u.chrom)
        for label,est in zip(['other','case','difference'],results):
            data0=dict(**meta,arm=label)
            assert np.isfinite(est).all()
            entry={**data0,**dict(zip(fields[mode],est[0]))}
            record['raw'].append(entry)
            record['arrays'][mode,group,method,label].append((info,est))
        if group=='KR_vs_Ac' and mode in ['common','core'] and method in ['calibrated','normal','full','fine']:
            nonzero=w.sum(0)>0
            record['weights'].append(pd.DataFrame(dict(**meta,site=u.index.values[nonzero],case=arm[nonzero],
                   weight=w.sum(0)[nonzero],cell=bins[rules][nonzero])))
    print(prefix,info['early'],info['adult'],info['test_sex'],mode,group,len(record['support']),flush=True)


def summary(record,fields):
    rows=[]
    for (mode,group,model,arm),values in record['arrays'].items():
        if len(values)!=8:continue
        assert {(meta['early'],meta['adult'],meta['test_sex']) for meta,z in values}==set(
            (e,a,sex) for (e,a),sex in ALL_FOLDS)
        a=np.stack([v for meta,v in values])
        mean=a.mean(0)
        low,high=traj.margins(mean)
        # Average the two alternative design choices contributing to an
        # individual early or adult pair before estimating between-pair spread.
        for j,endpoint in enumerate(fields[mode]):
            tag=dict(mode=mode,contrast=group,model=model,arm=arm,endpoint=endpoint)
            stats=dict(value=mean[0,j],lo=low[j],hi=high[j],smallest=a[:,0,j].min(),largest=a[:,0,j].max())
            if endpoint in READ:
                sex_batch=defaultdict(list)
                for meta,arr in values:
                    if 'P12' in endpoint:batch=3-meta['early']
                    elif 'adult' in endpoint:batch=3-meta['adult']
                    else:continue
                    sex_batch[meta['test_sex']+str(batch)].append(arr[0,j])
                if sex_batch:
                    pooled={k:np.mean(c) for k,c in sex_batch.items()}
                    assert len(pooled)==4
                    observed=np.array(list(pooled.values()))
                    np.testing.assert_allclose(observed.mean(),mean[0,j],atol=1.e-8)
                    d=student.ppf(.975,3)*np.std(observed,ddof=1)/2
                    stats.update(**pooled,pool_lo=mean[0,j]-d,pool_hi=mean[0,j]+d)
            rows.append(dict(**tag,**stats))
    return pd.DataFrame(rows)


def main(args):
    prefix=args.direction+'_'+args.kind+'_'+args.analysis
    z=load()
    record={k:[] for k in ['support','raw','problems','weights']}
    record['arrays']=defaultdict(list)
    fields={}
    modes=['core','common']
    groups=GROUPS[1:]
    if args.analysis=='main':
        groups=['KR_vs_Ac']
        modes.extend(['atlas','regional'])
    if args.analysis=='pairs':groups=['K_in_R','R_in_K']
    if args.analysis=='others':groups=['K_no_R','R_no_K','Ac_all','Ac_alone','ATAC_all']
    for info,t in assignments(z,args.direction,args.kind):
        arms=contrasts(t)
        for group in groups:
            for mode in modes:evaluate(t,info,mode,group,arms[group],record,prefix,fields)
    estimates=summary(record,fields)
    write(pd.DataFrame(record['support']),TAB/f'{prefix}_support.tsv.gz')
    write(pd.DataFrame(record['raw']),TAB/f'{prefix}_assignments.tsv.gz',float_format='%.11g')
    write(pd.DataFrame(record['problems'],columns=[*DESIGN,'mode','contrast','model','message','n_case','n_other']),
          TAB/f'{prefix}_problems.tsv')
    write(estimates,TAB/f'{prefix}_effects.tsv.gz',float_format='%.11g')
    if record['weights']:
        w=pd.concat(record['weights'],ignore_index=True)
        path=TAB/(prefix+'_weights.parquet')
        w.to_parquet(path,index=False,compression='zstd')
        pd.testing.assert_frame_equal(w,pd.read_parquet(path,use_threads=False))
        print(path,path.stat().st_size,hash_file(path))
    show=['total_P12_ctrl','total_adult_ctrl','hmc_adult_ctrl','total_P12','total_adult','total_interaction',
          'hmc_adult','mc_adult','k4_d','ring_d','ac_d','atac_d','ub_d']
    print(estimates.query("arm=='difference' and endpoint in @show").pivot(
            index=['contrast','mode','model'],columns='endpoint',values='value').round(3).to_string())
    if prefix=='gain_quadratic_main':
        prior=read(R/'investigations/direction/results/mature_observed.tsv.gz')
        v=prior.query("profile=='all_lab' and unit=='windows' and restriction=='all' and design=='separate'")
        for name,arm in [('case','H3K4me3_RING1B'),('other','H3K27ac_loss')]:
            here=estimates[(estimates['mode']=='core')&(estimates.model=='raw')&(estimates.arm==name)].set_index('endpoint')
            for field,base in [('total_adult','adult'),('total_P12','young'),('total_interaction','interaction')]:
                np.testing.assert_allclose(here.at[field,'value'],v[v.arm==arm][base].mean(),atol=1.e-5)
        print('verified each primary unadjusted arm against first mixture analysis')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('direction',choices=DIRECTIONS)
    p.add_argument('kind',choices=['quadratic','trees'])
    p.add_argument('analysis',choices=['main','pairs','others'])
    main(p.parse_args())
