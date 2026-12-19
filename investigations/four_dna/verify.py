# investigations/four_dna/verify.py
"""Independent reduction from the saved arm weights, including pool matching by sample name."""
from inputs import A, ARMS, B, COLS, I, P, T, np, pd, read, roster, save, digest
from match import ANALYSES

CONTRAST={'concordant':(3,0), 'discordant':(1,2)}


def query(path,model,t):
    z=pd.read_parquet(T/(path+'_weights.parquet'),use_threads=False)
    both=z[z.policy=='all'].set_index(['train','landmark'])
    if model=='original':
        return [t[ARMS].to_numpy()]*2
    return [both.loc[j].loc[t.landmark,ARMS].to_numpy() for j in (2,1)]


def supported(prefix,model):
    fit=read(T/(prefix+'_fits.tsv.gz'))
    n=288 if model=='original' else 576
    assert len(fit)==n and not fit.duplicated(['train','rotation']).any()
    # Comparisons across specifications rely on identical rotation support.
    # A failure requires examining it before interpreting those comparisons.
    assert fit.error.isna().all(),(prefix,fit.error.notna().sum())
    assert fit.converged.all() and fit.max_smd.max()<1e-6
    assert fit.minimum_ess.min()>=20 and fit.maximum_weight.max()<=.35
    print(prefix,'fits',n,'minimum ESS',fit.minimum_ess.min(),'max SMD',fit.max_smd.max(),flush=True)
    return dict(fits=n,minimum_ess=fit.minimum_ess.min(),max_mass=fit.maximum_weight.max(),
                stops=(~fit.bfgs_success).sum(),max_correction=fit.max_weight_change.max(),
                max_smd=fit.max_smd.max())


def source():
    libs=read(A/'libraries.tsv')
    a=libs[libs.condition=='control'].copy()
    b=libs[libs.condition=='mutant'].copy()
    for x in (a,b):
        x['test']=[int(r.sample_id[-1]) if r.stage=='P12' else r.batch for r in x.itertuples()]
    joined=a.merge(b,on=['stage','test','sex'],suffixes=('_control','_mutant'),validate='1:1')
    assert len(joined)==8
    return joined


def independent(t,v,w,cohorts,j,k,band):
    # Directly subtract within site before weighing. Use pool metadata to
    # select the weights trained in the complementary fold.
    estimates={}
    for r in cohorts.itertuples():
        c=v[[f'{p}{r.offset_control}' for p in 'TMH']].to_numpy()
        m=v[[f'{p}{r.offset_mutant}' for p in 'TMH']].to_numpy()
        mass=w[r.test-1]
        d=mass[:,j]/mass[:,j].sum()-mass[:,k]/mass[:,k].sum()
        est=d@(m-c)
        estimates[r.stage,r.sex[0]+str(r.test)]=est
    return estimates


def directions(rows,t,v,w,tag):
    # Fractions of nonzero-weight landmarks indicate spread. The weighted
    # estimates use the matching fold for each batch. These are noisy observed
    # means and do not classify loci by the sign of their true response.
    for form in 'TMH':
        batch=[]
        for offsets in [(8,10),(9,11)]:
            batch.append(sum(v[f'{form}{b+4}']-v[f'{form}{b}'] for b in offsets).values/2)
        pooled=np.mean(batch,axis=0)
        for j,label in enumerate(ARMS):
            mass=np.mean([a[:,j] for a in w],axis=0)
            ix=mass>0
            y=pooled[ix]
            u=mass[ix]/mass[ix].sum()
            order=y.argsort()
            cuts=u[order].cumsum().searchsorted([.25,.5,.75])
            q=y[order[cuts]]
            prop=np.mean([np.average(batch[b]>0,weights=w[b][:,j]) for b in (0,1)])
            rows.append(dict(**tag,arm=label,form=form,sites=len(t),nonzero=len(y),
                             positive=(y>0).sum(),negative=(y<0).sum(),zero=(y==0).sum(),
                             Q25=q[0],median=q[1],Q75=q[2],weighted_positive_pooled=u@(y>0),
                             weighted_positive_held_batch=prop))


if __name__=='__main__':
    for line in read(T/'sources.tsv').itertuples():
        from inputs import R
        assert digest(R/line.path)==line.sha256
    old=pd.read_parquet(I/'four_dna.parquet',use_threads=False)
    old=old[(old.n>0)&~(old.cre|old.artifact|old.gap)].set_index(['scope','landmark'])
    tile=pd.read_parquet(T/'tile.parquet',use_threads=False)
    tile=tile[tile.tile_ok].set_index('landmark')
    effects=read(T/'effects.tsv.gz')
    effects=effects[effects.method!='published_weights'].set_index(
        ['analysis','method','contrast','stage','band','form'])
    assert effects.index.is_unique
    rna=read(T/'rna.tsv').set_index(['analysis','method','contrast'])
    cohorts=source()
    summary=[]; inspect=[]; distribution=[]
    for case,(panel,regions,models) in ANALYSES.items():
        frames={k:(tile if k=='tile' else old.loc[k]) for k in regions}
        t=roster(panel)
        for frame in frames.values():
            t=t[t.landmark.isin(frame.index)]
        for model in models:
            prefix=case+'_'+model
            qc=supported(prefix,model)
            label='frozen' if model=='original' else model
            key=dict(analysis=case,method=label)
            w=query(prefix,model,t)
            assert all(min(v.sum(0))>.99999999 for v in w)
            checks=read(T/(prefix+'_checks.tsv.gz'))
            probes=['checked_m','checked_k','held_control_m','held_control_k','tri_c','tri_d','held_rna']
            if panel=='genes':
                probes.append('training_rna')
            averaged=checks.groupby('arm')[probes].mean().loc[ARMS]
            for lab,(j,k) in CONTRAST.items():
                diff=averaged.iloc[j]-averaged.iloc[k]
                inspect.append(dict(**key,contrast=lab,**diff.to_dict()))
                if panel=='genes':
                    assert abs(diff.held_rna-rna.loc[(case,label,lab),'estimate'])<1e-8
                if model in ['tri','rna']:
                    assert max(abs(diff.tri_c),abs(diff.tri_d))<1e-8
                if model=='rna':
                    assert abs(diff.training_rna)<1e-8
            discrepancies=[]
            for band,frame in frames.items():
                v=frame.loc[t.landmark]
                if model=='dna':
                    directions(distribution,t,v,w,dict(**key,band=band))
                for lab,(j,k) in CONTRAST.items():
                    actual=independent(t,v,w,cohorts,j,k,band)
                    for (age,batch),effect in actual.items():
                        for f,estimate in zip('TMH',effect):
                            published=effects.loc[(case,label,lab,age,band,f),batch]
                            discrepancies.append(abs(estimate-published))
            assert max(discrepancies)<1e-8
            summary.append(dict(**key,sites=len(t),**qc,n_checked=len(discrepancies),max_error=max(discrepancies)))
    save(summary,'verified.tsv')
    save(inspect,'markers.tsv')
    save(distribution,'distributions.tsv')
    print('independent comparisons',sum(r['n_checked'] for r in summary),
          'max difference',max(r['max_error'] for r in summary))
    save([dict(file=p.name,bytes=p.stat().st_size,sha256=digest(p))
          for p in sorted(T.iterdir()) if p.name!='inventory.tsv'],'inventory.tsv')
