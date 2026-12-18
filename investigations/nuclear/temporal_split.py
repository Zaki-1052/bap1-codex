# investigations/nuclear/temporal_split.py
"""Balance the normal history contrasts on study control measurements in different libraries."""
from refine_history import *
from itertools import product

def load_inputs():
    d,protein,dna=fixed('lineage')
    x=read(TAB/'normal_lineage_scores.tsv.gz')
    r=read(TAB/'history_access_controls.tsv.gz')
    assert np.array_equal(x.source_index,r.source_index)
    assert np.array_equal(d.loc[d.d8.ge(.15),'source_index'],x.source_index)
    eligible=np.flatnonzero(d.d8.ge(.15))
    s=x.copy()
    for key in ['distance','nCG','GC']:s[key]=r[key]
    for key in [c for c in r if c.startswith('P')]:s[key]=np.log2(r[key]+1.)
    s['base4']=np.log2(s.d4+.05)
    s['base8']=np.log2(s.d8+.05)
    s['base14']=np.log2(s.d14+.05)
    s['raw7']=np.log2(s.Frank_P7+.1)
    s['raw60']=np.log2(s.Frank_P60+.1)
    return s,protein[eligible],dna[eligible]


def split_table():
    t=ORDER[ORDER.mark.isin(['ac','ub','me3','atac'])].copy()
    t=t[t.stage.isin(['P12','adult'])]
    f=read(R/'investigations/fragments/results/public_metadata.tsv').set_index('public_name')
    assert f.index.is_unique
    t['arm']=np.nan
    t['nominal_date']=''
    prefix={'ub':'H2AK119ubLate','me3':'H3K27me3Late','ac':'H3K27acLate'}
    for row in t.itertuples():
        if row.stage=='P12':
            assert row.batch in ['230815','241206']
            group=int(row.batch=='241206')
            label=row.batch
        elif row.mark=='atac':
            assert row.batch in ['2025-03-10','2025-07-31']
            group=int(row.batch=='2025-07-31')
            label=row.batch
        else:
            # Split by nominal collection year under the numbered sample mapping.
            # No same-mouse pairing across immunoprecipitations is assumed.
            key=prefix[row.mark]+row.condition.capitalize()+str(row.replicate)
            label=f.loc[key,'collection_date']
            group=int(label.startswith('2025'))
        t.loc[row.Index,['arm','nominal_date']]=group,label
    b=t.groupby(['stage','mark','arm','condition']).size().unstack()
    assert (b.ctrl==b.mut).all() and b.min().min()>=2
    print(b.to_string())
    return t


def baseline(s,signal,dna,table,c,h):
    x=s.copy()
    cols=[]
    for (stage,mark),m in table[table.condition.eq('ctrl')&table.arm.eq(c)].groupby(['stage','mark']):
        key=f'lab_{stage}_{mark}'
        x[key]=np.log2(signal[:,m.index].mean(axis=1)+.25)
        cols.append(key)
    for stage,j in [('P12',0),('adult',8)]:
        for tag in ['core_mc','core_hmc','flank_mc','flank_hmc']:
            key='lab_'+stage+'_'+tag
            x[key]=dna[:,[j+h,j+h+2],CT.index(tag)].mean(axis=1)
            cols.append(key)
    return x,cols


def holdout(s,table,signal,dna,a,b,c,h):
    """The held-out control values here had no role in choosing a,b within this split."""
    r=table[table.arm.eq(1-c)]
    values=[]
    for (age,mark),f in r.groupby(['stage','mark']):
        z=signal[:,f.index]
        d=f[['stage','mark','track','condition']].copy()
        d['high']=a@z;d['low']=b@z
        d['measurement']=np.log2(d.high/d.low)
        values.append(d.assign(method='ratio'))
        values.append(d.assign(method='average_log',measurement=(a-b)@np.log2(z+.25)))
    for age,offset in [('P12',0),('adult',8)]:
        j=offset+np.array([1-h,3-h,5-h,7-h])
        d=META.loc[j,['sample_id','stage','condition']].rename(columns={'sample_id':'track'})
        assert d.stage.eq(age).all() and d.condition.tolist()==['control','control','mutant','mutant']
        d['condition']=['ctrl','ctrl','mut','mut']
        for mark in CT:
            x=dna[:,j,CT.index(mark)]
            u=a@x;v=b@x
            values.append(d.assign(mark=mark,method='mean',high=u,low=v,measurement=u-v))
    return pd.concat(values,ignore_index=True)


def run():
    references,signal,dna=load_inputs()
    t=split_table()
    write(t.drop(columns=['path','root','relative'],errors='ignore'),TAB/'temporal_split_samples.tsv')
    key=pd.read_parquet(TAB/'normal_lineage_groups.parquet',use_threads=False)
    stats=[];lib=[];support=[];weights=[];metadata=[]
    for target,opposite in [('Frank','Zhao'),('Zhao','Frank')]:
        choose=key[(key.rule=='given_'+opposite)&(key.reference==target)]
        assert np.array_equal(choose.source_index,references.source_index)
        y=choose.value.to_numpy()
        valid=y!=0
        X=references.loc[valid].reset_index(drop=True)
        positive=y[valid]>0
        v=signal[valid];w=dna[valid]
        for c,h in product([0,1],repeat=2):
            z,fields=baseline(X,v,w,t,c,h)
            normal=options(target)['all_measured']
            chrom=[k for k in fields if not k.endswith(('mc','hmc'))]
            levels=[k for k in fields if k not in chrom]
            assert len(chrom)==7 and len(levels)==8
            for name,extra in [('external',[]),('study_chromatin',chrom),('study_CG',levels),('study_both',fields)]:
                a,b,err=overlap(z[normal+extra],positive)
                meta=dict(target=target,c=c,h=h,model=name,ess_high=1./(a@a),ess_low=1./(b@b),error=err)
                weights.append(X[['chrom','source_index','center']].assign(high=a,low=b,**meta))
                for k in normal+fields+[target,opposite]:
                    s=z[k].to_numpy()
                    support.append(dict(**meta,quantity=k,difference=(a-b)@s,standardized=(a-b)@s/s.std()))
                d=holdout(X,t,v,w,a,b,c,h)
                lib.append(d.assign(**meta))
                # Average the held-out log ratios within genotype. Large-scale
                # uncertainty comes from the original unsplit biological models.
                for (age,mark,scale),q in d.groupby(['stage','mark','method']):
                    vals=q.groupby('condition').measurement.mean()
                    stats.append(dict(**meta,stage=age,mark=mark,method=scale,control=vals.ctrl,mutant=vals.mut,
                                      delta=vals.mut-vals.ctrl))
                print(target,c,h,name,round(1/(a@a)),round(1/(b@b)),round(err,7),flush=True)
    final=pd.DataFrame(stats)
    write(final,TAB/'temporal_split_effects.tsv.gz',float_format='%.10g')
    write(pd.concat(lib,ignore_index=True),TAB/'temporal_split_libraries.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(support),TAB/'temporal_split_balance.tsv.gz',float_format='%.10g')
    pd.concat(weights,ignore_index=True).to_parquet(TAB/'temporal_split_weights.parquet',index=False,compression='zstd')
    group=final.groupby(['target','model','stage','mark','method'])
    d=group.agg(ess_high=('ess_high','min'),ess_low=('ess_low','min'),control=('control','mean'),
                delta=('delta','mean'),min_split=('delta','min'),max_split=('delta','max')).reset_index()
    write(d,TAB/'temporal_split_summary.tsv',float_format='%.10g')
    print(d.query("stage=='adult' and mark in ['ac','atac','core_sum','focal_hmc'] and method!='average_log'").
          pivot(index=['target','model'],columns='mark',values='delta').round(3).to_string())


if __name__=='__main__':run()
