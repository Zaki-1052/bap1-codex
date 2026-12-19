# investigations/masking/rematch.py
"""Does the matched DNA response recur with the H2AK119ub fragment counts?

Use only other control libraries to learn the normal DNA calibration.
Distinguish a common confirmation on all counts from a reversal of
collection roles in an entirely read-based H2AK119ub screen.
"""
import sys
from collections import defaultdict
from argparse import ArgumentParser

from comparison import read_data,RESULT,WEIGHTS,META,R,W,read,write,hash_file,np,pd
sys.path.insert(0,str(R/'investigations/regulatory_dna'))
import geography as geo

DNA=['total_P12_ctrl','total_adult_ctrl','hmc_P12_ctrl','hmc_adult_ctrl',
     'total_P12','total_adult','total_interaction','mc_adult','hmc_adult']
TRACKS=['ub_c','ub_d','ub12_c','ub12_d']
PRIMARY=['original','extra','positive','high','read_only']
RAW=['logc','logFC','logc2','logFC2','product']


def raw_measures(x,tag):
    """Reproduce archived central measurements, plus disjoint collection measurements."""
    published=pd.read_parquet(RESULT/f'paired_{tag}_genome.parquet',use_threads=False)
    pd.testing.assert_frame_equal(x[['chrom','start']],published[['chrom','start']])
    info=read(META/'public_metadata.tsv').set_index('run_accession')
    indices=[]; extra=[]
    for idx,m,y in read_data(tag):
        meta=info.loc[m.run].reset_index()
        assert (meta.public_name==m.label).all() and m.assay.eq('H2AK119ub_late').all()
        rank=meta.public_name.str[-1].astype(int)
        m=m.assign(pair=rank,sex=meta.sex,age=meta.age,day=meta.collection_date)
        assert m.groupby('pair')[['sex','age','day']].nunique().eq(1).all().all()
        assert m.groupby(['condition','pair']).size().eq(1).all()
        n=len(m)//2
        assert rank.nunique()==n
        cpm=y[:,1,0,:].astype(float)*1.e6/m['unique'].to_numpy()
        assert y.shape==(len(x),3,5,len(m))
        ctrl=m.condition.to_numpy()=='control'
        mask={idx:np.ones(len(m),bool)}
        indices.append(idx)
        if tag=='ub_6':
            mask.update(young=rank.isin([1,3,4]).to_numpy(),older=rank.isin([2,5,6]).to_numpy())
            extra=['young','older']
            assert not (mask['young']&mask['older']).any() and (mask['young']|mask['older']).all()
            assert set(m.day[mask['young']]).isdisjoint(m.day[mask['older']])
            assert set(m.age[mask['young']])=={'P50','P55'} and set(m.age[mask['older']])=={'P60','P68'}
        for name,k in mask.items():
            assert (k&ctrl).sum()==(k&~ctrl).sum()==k.sum()/2
            c=cpm[:,k&ctrl].mean(1)
            t=cpm[:,k&~ctrl].mean(1)
            d=np.log2((t+.25)/(c+.25))
            logc=np.log2(c+.25)
            depth=y[:,1,0,k].sum(1)
            if name==idx:
                for s,v in [('ctrl',c),('mut',t),('logFC',d),('coverage',depth)]:
                    np.testing.assert_allclose(v,published[idx+'_'+s],atol=1.e-12)
            vals=[logc,d,logc**2,d**2,d*logc,depth,d>0,d>.5,(d>.5)&(depth>=3*k.sum()/2)]
            for f,z in zip(RAW+['count','pos','up','hit'],vals,strict=True):
                x[name+'_'+f]=z
            print(name,[(r.run,r.sex,r.age,r.day,r.condition) for r in m[k].itertuples()],flush=True)
    return indices,extra


def track_terms(x):
    for name in TRACKS:x[name+'_sq']=x[name]**2
    x['early_pair']=x.ub12_c*x.ub12_d
    x['late_pair']=x.ub_c*x.ub_d
    return TRACKS+[a+'_sq' for a in TRACKS]+['early_pair','late_pair']


def weighted_quantile(y,w):
    support=w>0
    y=y[support];w=w[support]
    ix=np.argsort(y)
    c=np.cumsum(w[ix])
    assert np.isclose(c[-1],1.)
    return y[ix[c.searchsorted([.25,.50,.75])]]


def comparisons(x,indices,extra):
    raw=[k+'_'+f for k in indices for f in RAW]
    state=geo.BASE+track_terms(x)
    original=(x.ub_gain&~x.ub_loss&(x.ub_d>=.1)).to_numpy()
    pos=x[[k+'_pos' for k in indices]].all(axis=1).to_numpy()
    high=x[[k+'_hit' for k in indices]].all(axis=1).to_numpy()
    yield 'original',original,state
    yield 'extra',original,state+raw
    yield 'positive',original&pos,state+raw
    yield 'high',original&high,state+raw
    yield 'read_only',high,geo.BASE+raw
    for k in extra:
        yield 'select_'+k,x[k+'_hit'].to_numpy(),geo.BASE+[k+'_'+f for f in RAW]


def run(tag):
    x=geo.load()
    peaks=pd.read_parquet(geo.XFILE,columns=['chrom','start','ub_gain','ub_loss'],use_threads=False)
    pd.testing.assert_frame_equal(x[['chrom','start','ub_gain']],peaks[['chrom','start','ub_gain']])
    x['ub_loss']=peaks.ub_loss
    indices,extra=raw_measures(x,tag)
    assert indices==(['lab','full'] if tag=='ub_3' else ['lab'])
    measures=DNA+TRACKS+['ac_d','ring_d','k4_d','atac_d','T_lower5','T_higher5']
    raw_metrics=[j+'_'+k for j in indices+extra for k in ['logc','logFC','count','pos','hit']]
    fields=measures+raw_metrics
    check=read(WEIGHTS)
    by_assignment=[]; support=[]; weights=[]; series=defaultdict(list)
    for meta,t in geo.assignments(x,'gain','quadratic'):
        a,b,_=geo.contrasts(t)['KR_vs_Ac']
        assert not (a&b).any()
        q=t[a|b].copy()
        q['case']=a[a|b]
        q['T_lower5']=q.total_adult< -5-1.e-6
        q['T_higher5']=q.total_adult>5+1.e-6
        for scenario,ok,features in comparisons(q,indices,extra):
            z=q[ok]
            labels=z.case.values
            group=geo.strata(z,'normal')
            assert z.index.is_unique and len(features)==len(set(features))
            out=z[fields].to_numpy(float)
            assert np.isfinite(out).all()
            weight,diag=geo.bal.fit(z[features].to_numpy(float),labels,group)
            info=dict(**meta,scenario=scenario)
            support.append(dict(**info,eligible_KR=labels.sum(),eligible_Ac=(~labels).sum(),**diag))
            result=geo.ac.measurements(out,weight,z.chrom)
            for j,(arm,v) in enumerate(zip(['Ac','KR','difference'],result,strict=True)):
                code=dict(**info,arm=arm)
                row=dict(**code,**dict(zip(fields,v[0],strict=True)))
                if j<2:
                    sel=weight[j]>0
                    w=weight[j,sel]
                    u=z[sel]
                    assert np.isclose(w.sum(),1.) and u.case.eq(bool(j)).all()
                    row['n']=len(u)
                    for field in ['T_lower5','T_higher5']+[i+'_'+k for i in indices+extra for k in ['pos','hit']]:
                        row['n_'+field]=int(u[field].sum())
                    for name in indices+extra:
                        for lab,val in zip(['p25','p50','p75'],weighted_quantile(u[name+'_logFC'].to_numpy(),w),strict=True):
                            row[name+'_'+lab]=float(val)
                    if scenario=='original':
                        f=check[(check.early==meta['early'])&(check.adult==meta['adult'])&(check.test_sex==meta['test_sex'])]
                        src=f.loc[f.arm.eq('case' if j else 'other')]
                        np.testing.assert_array_equal(u.index,src.site)
                        np.testing.assert_allclose(w,src.weight,atol=1.e-10)
                        np.testing.assert_allclose(u.total_adult,src['T'],atol=1.e-6)
                    if scenario in ['positive','high','read_only','select_young','select_older']:
                        weights.append(pd.DataFrame(dict(**code,site=u.index,weight=w,chrom=u.chrom,start=u.start,
                            **{k:u[k] for k in fields})))
                by_assignment.append(row)
                series[scenario,arm].append(v)
        print(meta,len(support),flush=True)

    result=[]
    for (scenario,arm),parts in series.items():
        assert len(parts)==8
        y=np.stack(parts)
        avg=y.mean(0)
        low,high=geo.traj.margins(avg)
        for i,k in enumerate(fields):
            result.append(dict(scenario=scenario,arm=arm,term=k,value=avg[0,i],lo=low[i],hi=high[i],
                          min_assignment=y[:,0,i].min(),max_assignment=y[:,0,i].max()))
    estimates=pd.DataFrame(result)
    z=estimates.query("scenario=='original' and arm=='difference' and term=='total_adult'")
    assert np.isclose(z.value.item(),-14.90,atol=.01)
    status=pd.DataFrame(support)
    print(status.groupby('scenario')[['ess_case','ess_control']].min().round(2))
    show=DNA+[j+'_logFC' for j in indices+extra]+['ub_d']
    print(estimates.loc[estimates.term.isin(show)].pivot(index=['scenario','arm'],columns='term',values='value').round(3).to_string())
    print(status.groupby(['scenario','status']).size())
    for name,v in [('assignments',pd.DataFrame(by_assignment)),('support',status),('estimates',estimates)]:
        write(v,RESULT/f'rematch_{tag}_{name}.tsv.gz',float_format='%.11g')
    wfile=RESULT/f'rematch_{tag}_windows.parquet'
    matrix=pd.concat(weights,ignore_index=True)
    assert not matrix.duplicated(['early','adult','test_sex','scenario','site']).any()
    matrix.to_parquet(wfile,compression='zstd',index=False)
    pd.testing.assert_frame_equal(matrix,pd.read_parquet(wfile,use_threads=False))
    print('checked all original weights, raw means, support, tabulation and round-trip',len(matrix),hash_file(wfile))


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('tag',choices=['ub_6','ub_3'])
    run(parser.parse_args().tag)
