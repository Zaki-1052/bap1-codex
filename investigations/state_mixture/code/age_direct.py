# investigations/state_mixture/code/age_direct.py
"""Do P4–7 and P14 give opposite differentiating ATAC shifts on disjoint marker sets?"""
from common import *
from panels import eligible
from weighting import derive,balance,compare
from age import tails,residual,matched_weights,STEPS,genomic,PRIOR
from effects import stat

CANDIDATES = [
    ('P04P07diff',['P04diff','P07diff'],['P14diff']),
    ('P04diff',['P04diff'],['P14diff']),
    ('P07diff',['P07diff'],['P14diff']),
    ('P04vsP07',['P04diff'],['P07diff']),
    ('P04P07mat',['P04mat','P07mat'],['P14mat'])]
EVAL = [('none','all'),('March','July'),('July','March')]


def dependence(x,anchor):
    old = parquet(OUT/'age_weights.parquet').set_index('fit')
    tab = readtab(OUT/'age_markers.tsv.gz')
    y = readtab(OUT/'age_libraries.tsv.gz')
    out = []
    for train in ['F','M']:
        for region in ['all','distal']:
            for rule in ['conditional','rank500','published']:
                if region=='distal' and rule=='published':continue
                a = tab.loc[(tab.train==train)&(tab.subset==region)&(tab.method==rule)&
                            tab.bulk_test.eq('all')&tab.assay.eq('end')].set_index('step')
                names = a.loc[['P04P07diff','P14diff'],'fit']
                frames = old.loc[names]
                values,markers = [],[]
                for row in frames.itertuples():
                    weights = np.zeros(len(x))
                    weights[row.a]=row.wa
                    weights[row.b]=-row.wb
                    assert not np.any(weights[~anchor])
                    values.append(weights[anchor])
                    markers.append(np.r_[row.a,row.b])
                lobes = y[(y.fit.isin(names))&y.assay.eq('end')].set_index('fit').loc[names,NAMES].to_numpy()
                first,second = values
                shared = (first!=0)&(second!=0)
                opposite = first*second<0
                out.append(dict(train=train,region=region,kind=rule,
                     n_first=len(markers[0]),n_second=len(markers[1]),overlap=shared.sum(),
                     opposite=opposite.sum(),weight_corr=np.corrcoef(first,second)[0,1],
                     common_mass=.5*np.minimum(abs(first),abs(second)).sum(),
                     **stat(lobes[0]-lobes[1])))
    return pd.DataFrame(out)


def distinct(x,anchor,profiles,tech,controls,raw):
    records = []
    signal = []
    source = []
    odd = (x.chrom.str[3:].astype(int).to_numpy()%2==1)
    for train,test in [('F','M'),('M','F')]:
        prof = profiles[train][STATES]
        for code in [0,1]:
            z = []
            meta = dict(train=train,normal_test=test,early_half='odd' if code else 'even')
            for label,part in [('P04P07diff',odd==code),('P14diff',odd!=code)]:
                s = STEPS[label]
                idx = np.flatnonzero(anchor&part)
                a,b = tails(idx,residual(idx,prof,s))
                wa,wb,diagnostic = matched_weights(prof,tech,None,s,a,b)
                view = profiles[test]
                ref = np.log2((wa@view.iloc[a].to_numpy())/(wb@view.iloc[b].to_numpy()))
                fit = wa@raw[a]
                denom = wb@raw[b]
                dif = np.log2(fit/denom)
                z.append(dif)
                records.append(dict(**meta,target=label,n=len(a),**diagnostic,**stat(dif),
                                    **dict(zip(view.columns,ref))))
                signal.append(dict(**meta,target=label,**dict(zip(NAMES,dif))))
                source.append(dict(**meta,target=label,i=a,j=b,wi=wa,wj=wb))
            records.append(dict(**meta,target='difference',**stat(z[0]-z[1])))
    write(pd.DataFrame(records),'age_disjoint.tsv')
    write(pd.DataFrame(signal),'age_disjoint_libraries.tsv')
    save(pd.DataFrame(source),OUT/'age_disjoint_weights.parquet')


def balance_direct(prof,tech,signal,ii,jj,early,late,total):
    unrelated = [s for s in STATES if s not in early+late]
    idx = np.r_[ii,jj]
    z = prof.iloc[idx]
    panels = [z[unrelated].to_numpy(),np.log2(z[GC].to_numpy()+PRIOR),
              tech.iloc[idx].to_numpy(float)]
    if total:
        v = z[early].to_numpy().mean(1)+z[late].to_numpy().mean(1)
        panels.extend([v,np.log(v+PRIOR)])
    if signal is not None:
        panels.extend([signal[idx],np.log(signal[idx]+PRIOR)])
    design = np.column_stack(panels)
    return balance(design[:len(ii)],design[len(ii):],'overlap')


def normal_result(prof,ii,jj,wa,wb,early,late):
    x = pd.Series(wa@prof.iloc[ii].to_numpy(),index=prof.columns)
    y = pd.Series(wb@prof.iloc[jj].to_numpy(),index=prof.columns)
    u = np.log2(x/y)
    ge = np.log2(x[early].mean()/y[early].mean())
    gl = np.log2(x[late].mean()/y[late].mean())
    others = [s for s in STATES if s not in early+late]
    gc_rest = [s for s in [GC,*EARLIER] if s not in early+late]
    values = dict(early_shift=ge-u[GC],late_shift=gl-u[GC],direct=ge-gl,
                  span_other=np.ptp(u[others].to_numpy()),span_other_gc=np.ptp(u[gc_rest].to_numpy()))
    for label,selected in [('early',early),('late',late)]:
        a = x[selected].mean()/x[GC]-1.
        b = y[selected].mean()/y[GC]-1.
        for delta in [.02,.05,.10,.20]:
            values[label+str(round(100*delta))] = np.log2((1+delta*a)/(1+delta*b))
    return values,pd.DataFrame(dict(state=prof.columns,a=x,b=y,ratio=u)).reset_index(drop=True)


def run():
    x = positions()
    clean,anchor = eligible(x,'main')
    prev = readtab(LINEAGE/'cre_coordinates.tsv.gz',usecols=['order','separate_frank'])
    np.testing.assert_array_equal(prev.order,x.order)
    masks = {
        'main':anchor,
        'distal':anchor&x.primary.to_numpy(),
        'independent':anchor&~x.ref_type.notna().to_numpy()&prev.separate_frank.to_numpy(),
        'distance_20kb':clean&x.nearest_target.gt(20000).to_numpy(),
        'isolated':anchor&x.nearby_peak.gt(2000).to_numpy(),
        'visible_buffer':anchor&x.visible75.eq(651).to_numpy()
    }
    obs = {k:bulk_counts(k) for k in ASSAYS}
    counts = {k:normal_counts(x,k,fine=True) for k in ['F','M']}
    profiles,relative,tech,controls = derive(counts,x,anchor,obs['end'])
    overlap = dependence(x,anchor)
    write(overlap,'age_overlap.tsv')
    print(overlap[['train','region','kind','n_first','overlap','opposite','weight_corr','effect','lo','hi']].round(3).to_string(index=False))
    distinct(x,anchor,profiles,tech,controls,obs['end'])
    summary,tests,libraries,normal,weights = [],[],[],[],[]
    for train,test in [('F','M'),('M','F')]:
        prof = profiles[train]
        seen = {}
        for name,early,late in CANDIDATES:
            print(train,name,flush=True)
            for region,use in masks.items():
                if name!='P04P07diff' and region not in ['main','distal']:continue
                ids = np.flatnonzero(use)
                a = prof[early].to_numpy().mean(1)
                b = prof[late].to_numpy().mean(1)
                variants = [('main',.25,.20,True)]
                if region=='main' and name=='P04P07diff':
                    variants += [('floor1',1.,.2,True),('tails10',.25,.1,True),('tails33',.25,1./3,True),
                                 ('no_sum',.25,.2,False)]
                for rule,floor,fraction,total in variants:
                    score = (a+floor)/(b+floor)
                    ii,jj = tails(ids,score,int(len(ids)*fraction))
                    assess = EVAL if name=='P04P07diff' and region in ['main','distal'] and rule=='main' else EVAL[:1]
                    for old,new in assess:
                        wa,wb,quality = balance_direct(prof,tech,controls.get(old),ii,jj,early,late,total)
                        fit_id = 'direct_'+str(len(weights)+1)
                        meta = dict(fit_id=fit_id,train=train,normal_test=test,region=region,group=name,
                                  rule=rule,bulk_train=old,bulk_test=new,number=len(ii),available=len(ids),
                                  **quality)
                        for stage,sex in [('fit',train),('test',test)]:
                            info,data = normal_result(profiles[sex],ii,jj,wa,wb,early,late)
                            meta.update({stage+'_'+k:w for k,w in info.items()})
                            normal.append(data.assign(fit_id=fit_id,role=stage))
                        weights.append(dict(fit_id=fit_id,i=ii,j=jj,wi=wa,wj=wb))
                        methods = ASSAYS if (region=='main' and rule=='main' and new=='all') else ['end']
                        for assay in methods:
                            inference,ya,yb = compare(x,obs[assay],ii,jj,wa,wb,new)
                            row = dict(**meta,assay=assay,**inference)
                            summary.append(row)
                            values = np.log2(ya/yb)
                            libraries.append(dict(fit_id=fit_id,assay=assay,**dict(zip(NAMES,values))))
                            if region=='main' and rule=='main' and new=='all':
                                seen[name,assay] = values
        for c1,c2 in [('P04P07diff','P04P07mat'),('P04diff','P07diff')]:
            for assay in ASSAYS:
                v = seen[c1,assay]-seen[c2,assay]
                tests.append(dict(train=train,normal_test=test,assay=assay,a=c1,b=c2,**stat(v)))
    tab = pd.DataFrame(summary)
    write(tab,'age_direct.tsv.gz')
    write(pd.DataFrame(libraries),'age_direct_libraries.tsv.gz')
    write(pd.DataFrame(tests),'age_direct_comparisons.tsv')
    write(pd.concat(normal,ignore_index=True),'age_direct_profiles.tsv.gz')
    save(pd.DataFrame(weights),OUT/'age_direct_weights.parquet')
    print(tab.query("assay=='end' and (group=='P04P07diff' or region=='main')")[[
       'train','group','region','rule','bulk_test','ess_a','ess_b','test_direct','test_span_other_gc',
       'test_early5','test_late5','effect','lo','hi','ctrl_mean','permutations']].round(3).to_string(index=False))


if __name__=='__main__':
    run()
