# investigations/masking/raw_check.py
"""Verify the raw H2AK119ub comparisons from each library and refine balance on raw exposure."""
from common import R, W, AUTO, read, hash_file, write, np, pd, Path
from scipy.stats import t, wasserstein_distance

BASE=Path(__file__).resolve().parent
RESULT=BASE/'results'
DATA=R/'investigations/acquisition/results'
KEY=['scenario','early','adult','test_sex']
DNA=['total_P12_ctrl','total_adult_ctrl','hmc_P12_ctrl','hmc_adult_ctrl','total_P12',
     'total_adult','total_interaction','mc_adult','hmc_adult']
COL=['lab_logc','lab_logFC',*DNA]
SAMPLES=['F1','F2','M1','M2']


def get_table(tag):
    f=RESULT/f'rematch_{tag}_windows.parquet'
    print(f.name,hash_file(f))
    z=pd.read_parquet(f,use_threads=False)
    assert not z.duplicated(KEY+['site']).any() and (z.weight>0).all()
    expected=read(RESULT/f'rematch_{tag}_assignments.tsv.gz')
    got=z.groupby(KEY+['arm'])
    checked=[]
    for item,x in got:
        record=expected.set_index(KEY+['arm']).loc[item]
        a=x.weight.to_numpy()
        assert abs(a.sum()-1)<1e-8 and len(a)==int(record.n)
        cols=COL+(['full_logFC'] if tag=='ub_3' else ['young_logFC','older_logFC'])
        np.testing.assert_allclose(np.average(x[cols],axis=0,weights=a),record[cols].to_numpy(float),atol=1e-8)
        checked.append(item)
    print('Reconciled',len(checked),'weighted group summaries')
    return z


def recount(tag,z):
    # The same site can enter many different control assignments and tests.
    # All copies must map to exactly the same set of per-library counts.
    meta=read(RESULT/f'paired_counts_{tag}.tsv')
    full=pd.read_parquet(W/'retained/acquisition/full_panel.parquet',use_threads=False,
                columns=['chrom','start','flag_both','flag_ac_loss']+[f'{k}{i}' for i in range(16) for k in ['total','mc','hmc']])
    p=full.iloc[z.site].reset_index(drop=True)
    assert all(p.chrom==z.chrom) and all(p.start==z.start)
    assert np.array_equal(z.arm=='KR',p.flag_both&~p.flag_ac_loss)
    assert np.array_equal(z.arm=='Ac',p.flag_ac_loss&~p.flag_both)
    libs=read(DATA/'libraries.tsv')
    def find(stage,sex,batch,cond):
        k=libs[libs.stage.eq(stage)&libs.sex.str.startswith(sex.lower())&libs.condition.eq(cond)]
        if stage=='adult':k=k[k.batch.eq(batch)]
        else:k=k[k.sample_id.str.endswith('-'+str(batch))]
        return k.offset.item()
    for (e,a,sex),indices in z.groupby(['early','adult','test_sex']).indices.items():
        gene=z.iloc[indices]
        sub=p.iloc[indices]
        for mark in ['total','mc','hmc']:
            values=[]
            for stage,batch in [('P12',3-e),('adult',3-a)]:
                c,m=[find(stage,sex,batch,cond) for cond in ['control','mutant']]
                y=sub[mark+str(m)].to_numpy(float)-sub[mark+str(c)].to_numpy(float)
                if mark=='total':
                    np.testing.assert_allclose(gene[mark+'_'+stage+'_ctrl'],sub[mark+str(c)])
                    np.testing.assert_allclose(gene[mark+'_'+stage],y)
                if stage=='adult':np.testing.assert_allclose(gene[mark+'_adult'],y)
                values.append(y)
            if mark=='total':
                np.testing.assert_allclose(gene.total_interaction,values[1]-values[0])
    rows=[]
    for index,l in meta.groupby('index'):
        raw=[]
        for r in l.itertuples():
            file=W/f'retained/masking/windows/{r.number}_{index}.npz'
            assert hash_file(file)==r.hash
            with np.load(file) as m:
                value=m['frame'][z.site,m['bands'].tolist().index('near'),m['rules'].tolist().index('unique')]
                raw.append(value)
        counts=np.stack(raw,axis=1)
        scaled=(counts*1.e6)/l['unique'].to_numpy()
        labels=l.label.str[-1].astype(int).to_numpy()
        is_control=l.label.str.contains('Ctrl').to_numpy()
        assert np.array_equal(is_control,l.condition=='control')
        sets={index:np.ones(len(l),bool)}
        if tag=='ub_6':
            sets['young']=np.isin(labels,[1,3,4])
            sets['older']=np.isin(labels,[2,5,6])
        for key,subset in sets.items():
            total=counts[:,subset].sum(1)
            cpm=scaled[:,subset&is_control].mean(1)
            mut=scaled[:,subset&~is_control].mean(1)
            signal=np.log2(cpm+.25)
            delta=np.log2(mut+.25)-signal
            np.testing.assert_array_equal(total,z[key+'_count'])
            np.testing.assert_allclose(signal,z[key+'_logc'],atol=1.e-12)
            np.testing.assert_allclose(delta,z[key+'_logFC'],atol=1.e-12)
            np.testing.assert_array_equal((delta>.5)&(total>=3*(subset.sum()//2)),z[key+'_hit'])
        for scenario in ['read_only','high']:
            for arm in ['KR','Ac']:
                mask=(z.scenario==scenario)&(z.arm==arm)
                ldata=z[mask]
                weights=ldata.weight.to_numpy()/8
                assert abs(weights.sum()-1)<1.e-10 and ldata[index+'_hit'].all()
                y=weights@scaled[mask]
                for j,lib in enumerate(l.itertuples()):
                    rows.append(dict(tag=tag,scenario=scenario,group=arm,reference=index,run=lib.run,
                              pair=int(labels[j]),gt=lib.condition,cpm=y[j],norm=lib.unique))
    print('All observed site locations, assignment signs and raw library contributions verified')
    return rows


def rebalance(data,axis,dc,df):
    # On the smallest of the two initial masses for each measured
    # H2AK119ub bin, reweight both groups. No DNA outcomes enter.
    i=np.floor(data[[axis+'_logc',axis+'_logFC']].to_numpy()/[dc,df])
    bins=np.unique(i,axis=0,return_inverse=True)[1]
    group=data.arm.eq('KR').astype(int).to_numpy()
    amounts=np.zeros((len(np.unique(bins)),2))
    w=data.weight.to_numpy()
    np.add.at(amounts,(bins,group),w)
    weights=w*amounts.min(1)[bins]/amounts[bins,group]
    first=np.bincount(bins[group==0],weights=weights[group==0],minlength=len(amounts))
    second=np.bincount(bins[group==1],weights=weights[group==1],minlength=len(amounts))
    np.testing.assert_allclose(first,second,atol=1.e-12)
    return weights


def score(tag,z):
    book=[];results=[];cdfs=[]
    for scenario,s in z.groupby('scenario'):
        # The stricter bin test checks only the common no-BigWig screen.
        variants=[('original','lab',0.,0.)]
        if scenario=='read_only':
            axis='full' if tag=='ub_3' else 'lab'
            variants.extend([('coarse',axis,.5,.2),('narrow',axis,.25,.1),('fine',axis,.1,.05)])
        for option,axis,dc,df in variants:
            label=dict(tag=tag,scenario=scenario,adjustment=option,axis=axis,bin_logc=dc,bin_logFC=df)
            cols=COL+(['full_logc','full_logFC'] if tag=='ub_3' else ['young_logFC','older_logFC'])
            matrices=[]
            for (e,a,sex),sub in s.groupby(KEY[1:]):
                meta=dict(**label,early=e,adult=a,test_sex=sex,pair=sex+str(3-a))
                weights=sub.weight.to_numpy() if option=='original' else rebalance(sub,axis,dc,df)
                arms=[]
                for arm in ['Ac','KR']:
                    j=(sub.arm.to_numpy()==arm)&(weights>0)
                    local=sub[j]
                    w=weights[j]
                    mass=w.sum()
                    w=w/mass
                    ch=local.chrom.to_numpy()
                    obs=local[cols].to_numpy()
                    # Independent implementation. Refit no weights under the omissions.
                    y=np.array([np.average(obs[ch!=c],axis=0,weights=w[ch!=c]) for c in ['all',*AUTO]])
                    arms.append(y)
                    record=dict(**meta,arm=arm,n=len(w),mass=mass,ess=1/(w@w),max_weight=w.max(),
                                below5=int((local.total_adult< -5-1e-6).sum()),above5=int((local.total_adult>5+1e-6).sum()))
                    record.update(dict(zip(cols,y[0],strict=True)))
                    if scenario=='read_only' and option=='original' and tag=='ub_6':
                        for var,left,right in [('lab_logFC',0,2),('total_adult',-40,40)]:
                            v=local[var].values
                            for cut in np.linspace(left,right,321):
                                cdfs.append(dict(pair=meta['pair'],early=e,arm=arm,variable=var,cut=cut,
                                                 cdf=w[v<=cut].sum()))
                    book.append(record)
                matrices.append(np.stack([*arms,arms[1]-arms[0]]))
            assert len(matrices)==8
            cube=np.mean(matrices,axis=0)
            for arm,values in zip(['Ac','KR','difference'],cube,strict=True):
                h=t.ppf(.975,18)*values[1:].std(axis=0)*np.sqrt(18)
                for k,term in enumerate(cols):
                    results.append(dict(**label,arm=arm,term=term,value=values[0,k],
                            low=values[0,k]-h[k],high=values[0,k]+h[k]))
    t0=pd.DataFrame(results)
    p=t0[t0.adjustment=='original'].merge(read(RESULT/f'rematch_{tag}_estimates.tsv.gz'),
             on=['scenario','arm','term'],suffixes=['','_prior'],validate='one_to_one')
    assert len(p)==(t0.adjustment=='original').sum()
    np.testing.assert_allclose(p[['value','low','high']],p[['value_prior','lo','hi']],atol=2.e-8)
    print(tag,'reconstructed point estimates and omitted-chromosome intervals',len(p))
    return book,results,cdfs


if __name__=='__main__':
    print('pandas',pd.__version__,'numpy',np.__version__,flush=True)
    library=[];sources=[];full=[];dist=[]
    for tag in ['ub_6','ub_3']:
        data=get_table(tag)
        library.extend(recount(tag,data))
        checks,summary,plot=score(tag,data)
        sources.extend(checks)
        full.extend(summary)
        dist.extend(plot)
    s=pd.DataFrame(sources)
    r=pd.DataFrame(full)
    for name,rows in [('libraries',library),('support',sources),('estimates',full),('curves',dist)]:
        write(pd.DataFrame(rows),RESULT/f'checked_{name}.tsv.gz',float_format='%.11g')
    print(s.query("scenario=='read_only'").groupby(['tag','adjustment','arm'])[['n','mass','ess']].min())
    print(r.query("scenario=='read_only' and term=='total_adult'")[['tag','adjustment','arm','value','low','high']].round(3).to_string(index=False))
