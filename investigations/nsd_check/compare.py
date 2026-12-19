# investigations/nsd_check/compare.py
"""Compare aggregate deposited-signal values. Never assign mouse-level uncertainty."""
from audit import (np,pd,AUTO,R,OUT,GROUPS,digest,write)
from overlay import FOLDS
from scipy.stats import t

MINUS_ONE=t.ppf(.975,18)
WEIGHTFILE=R/'regulatory_dna/results/gain_quadratic_main_weights.parquet'
MEASURES=['raw','binary','forward','reverse','positive','partial','known_three','low','high']
COLUMNS=['n','shared','gc_pc','normal_p12','normal_adult']
COLUMNS+=[g+'_'+var for g in GROUPS for var in MEASURES]


def index_sets(x):
    sel=x.flag_both.to_numpy()
    ac=x.flag_ac_loss.to_numpy()
    neither=x.flag_neither.to_numpy()
    return {'all':np.ones(len(x),bool),'both':sel,'ac_loss':ac,'overlap':sel&ac,
            'KR':sel&~ac,'Ac':ac&~sel,'background':neither&~ac}


def stratify(x,fold):
    # No cortical signal enters the strata.
    early=x['normal_p12'].to_numpy()//5
    adult=x['normal_adult'].to_numpy()//5
    dna=(early*21+adult).astype(int)
    assert (early>=0).all() and (adult<=20).all() and (adult>=0).all() and (early<=20).all()
    density=np.searchsorted([7,10,15],x.n,side='right')
    complete=(21*dna+x.gc.to_numpy()//25)*4+density
    return {'unweighted':np.zeros(len(x),int),'trajectory':dna,'trajectory_sequence':complete.astype(int)}


def overlap(sel1,sel2,strata):
    counts=np.array([np.bincount(strata[s],minlength=strata.max()+1) for s in [sel1,sel2]])
    mass=counts.min(axis=0)
    assert mass.sum()>0
    weights=[]
    for s,count in zip([sel1,sel2],counts):
        w=np.zeros_like(strata,dtype=float)
        w[s]=mass[strata[s]]/count[strata[s]]
        np.testing.assert_allclose(np.bincount(strata,weights=w),mass)
        weights.append(w)
    return weights


def estimate(x,w,label):
    ids=np.flatnonzero(w>0)
    p=w[ids]
    assert p.size>1 and np.isfinite(p).all()
    p=p/p.sum()
    a=x.iloc[ids]
    z=a[COLUMNS].to_numpy(float)
    assert np.isfinite(z).all()
    avg=p@z
    d=dict(zip(COLUMNS,avg))
    for v in MEASURES:
        d['change_'+v]=d['ncko_'+v]-d['ncwt_'+v]
    d['adverse_low']=d['ncko_low']-d['ncwt_high']
    d['adverse_high']=d['ncko_high']-d['ncwt_low']
    obs=a.ncko_raw.to_numpy()-a.ncwt_raw.to_numpy()
    np.testing.assert_allclose(d['change_raw'],p@obs,atol=1e-10)
    chrom=pd.Categorical(a.chrom,categories=AUTO).codes
    assert np.min(chrom)>=0
    omitted=(p@obs-np.bincount(chrom,weights=p*obs,minlength=19))/(1-np.bincount(chrom,weights=p,minlength=19))
    assert np.isfinite(omitted).all()
    m=chrom!=0
    np.testing.assert_allclose(omitted[0],np.average(obs[m],weights=p[m]),atol=1e-10)
    info=dict(label=label,windows=len(ids),dyads=a.shared.sum(),ess=1/(p@p),max_weight=p.max(),
              score_lower=(obs<0).sum(),score_equal=(obs==0).sum(),score_higher=(obs>0).sum())
    return {**info,**d},omitted


def interval(point,jack):
    err=np.sqrt(18/19*np.sum((jack-jack.mean())**2))
    return dict(lo=point-MINUS_ONE*err,hi=point+MINUS_ONE*err,omit_min=jack.min(),omit_max=jack.max())


def contrast(x,weights,left,right,params):
    a,j=estimate(x,weights[0],left)
    b,k=estimate(x,weights[1],right)
    d={name:a[name]-b[name] for name in a if name.startswith('change_') or name in COLUMNS}
    # A lower bound subtracts the upper bound for the other arm.
    d.update(adverse_low=a['adverse_low']-b['adverse_high'],adverse_high=a['adverse_high']-b['adverse_low'])
    core={**params,'left':left,'right':right,**d,**interval(d['change_raw'],j-k)}
    stats=[]
    for side,obs,loo in [('left',a,j),('right',b,k)]:
        core.update({side+'_'+key:obs[key] for key in ['windows','ess','dyads','change_raw']})
        stats.append({**params,'left':left,'right':right,'side':side,**obs,**interval(obs['change_raw'],loo)})
    return core,stats


def original(x,fold,subset,known):
    design=known[(known.early==int(fold[0]))&(known.adult==int(fold[1]))]
    assert set(design.test_sex)=={'F','M'}
    for sex,rows in design.groupby('test_sex'):
        weights=[]
        retained=[]
        for label,case in [('KR',True),('Ac',False)]:
            data=rows[rows.case==case]
            assert data.site.is_unique and subset[label][data.site].all()
            w=np.zeros(len(x))
            w[data.site]=data.weight
            np.testing.assert_allclose(w.sum(),1,atol=1e-6)
            weights.append(w)
        yield sex,weights


def main():
    source=OUT/'windows.parquet'
    print(source,digest(source))
    x=pd.read_parquet(source,use_threads=False)
    print(WEIGHTFILE,digest(WEIGHTFILE))
    calibration=pd.read_parquet(WEIGHTFILE,use_threads=False).query("mode=='core' and model=='calibrated'")
    assert calibration.contrast.nunique()==1 and set(calibration.direction)=={'gain'}
    x['gc_pc']=x.gc/5
    for group in GROUPS:
        for v in MEASURES:
            x[group+'_'+v]*=100
    rows=[];details=[];descriptive=[];coverage=[]
    supports={'complete':(x.shared==x.n).to_numpy(),'min3':(x.shared>=3).to_numpy()}
    masks=index_sets(x)
    assert (masks['KR']&x.gain11).sum()==3138 and (masks['Ac']&x.gain11).sum()==7037
    for fold in FOLDS+['unanimous']:
        for a in ['p12','adult']:
            x['normal_'+a]=x[a+fold] if fold!='unanimous' else x[[a+s for s in FOLDS]].mean(1)
        bins=stratify(x,fold)
        for direction in ['gain','loss']:
            sel=(x[direction+fold] if fold!='unanimous' else x[direction+'_votes']==4).to_numpy()
            groups={label:sel&mask for label,mask in masks.items()}
            counts=dict(fold=fold,direction=direction)
            for label,idx in groups.items():
                rec=x[idx]
                coverage.append({**counts,'label':label,'eligible':len(rec),
                                 'complete':supports['complete'][idx].sum(),'min3':supports['min3'][idx].sum(),
                                 **rec[['n','aligned','reversed','ncwt_paired','ncko_paired','shared']].sum().to_dict()})
            for mode,keep in supports.items():
                params={**counts,'support':mode}
                for label,idx in groups.items():
                    use=idx&keep
                    if use.sum()<20:
                        print('too few windows to summarize',params,label,use.sum())
                        continue
                    obs,j=estimate(x,use.astype(float),label)
                    descriptive.append({**params,**obs,**interval(obs['change_raw'],j)})
                if direction=='loss':continue
                for left,right in [('KR','Ac'),('KR','background'),('Ac','background')]:
                    for model,strata in bins.items():
                        weights=overlap(groups[left]&keep,groups[right]&keep,strata)
                        res,stats=contrast(x,weights,left,right,{**params,'model':model})
                        rows.append(res);details.extend(stats)
                if fold=='unanimous':continue
                for sex,w in original(x,fold,groups,calibration):
                    mass=[np.sum(z[keep]) for z in w]
                    res,stats=contrast(x,[z*keep for z in w],'KR','Ac',
                        {**params,'model':'calibrated_'+sex,'retained_KR':mass[0],'retained_Ac':mass[1]})
                    rows.append(res);details.extend(stats)
        for mode,keep in supports.items():
            gain=(x['gain'+fold] if fold!='unanimous' else x.gain_votes==4).to_numpy()
            loss=(x['loss'+fold] if fold!='unanimous' else x.loss_votes==4).to_numpy()
            w=[(keep&idx).astype(float) for idx in [gain,loss]]
            res,stats=contrast(x,w,'gain','loss',dict(fold=fold,direction='both',support=mode,model='unweighted'))
            rows.append(res);details.extend(stats)
        print('finished',fold,flush=True)
    d=pd.DataFrame(rows)
    write(d,'contrasts.tsv')
    write(pd.DataFrame(details),'arms.tsv')
    write(pd.DataFrame(descriptive),'groups.tsv')
    write(pd.DataFrame(coverage),'support.tsv')
    print(d.query("fold=='11' and support=='complete'")[['left','right','model','left_windows','right_windows',
        'left_change_raw','right_change_raw','change_raw','lo','hi','change_binary','adverse_low','adverse_high']].round(3).to_string(index=False))


if __name__=='__main__':
    main()
