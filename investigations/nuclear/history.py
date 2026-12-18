# investigations/nuclear/history.py
"""Compare quantitative normal H3K27ac histories at identical genomic centers and P14 activity strata."""
from timing_strength import *
from scipy.stats import spearmanr
from itertools import combinations
import numpy as np,pandas as pd
import sys

PRIMARY='dedup75'
VERSIONS=['dedup75','dedup0','dedup125','q75','all75']
NAMES=['Zhao','Frank','Laas']
RETAIN=['ac','ub','me3','atac','k36me2','ring']
PROG=R/'investigations/progression/results'


def normal_counts(panel,d):
    files=read(TAB/'frank_valid_reads.tsv').merge(read(TAB/'frank_realignments.tsv')[['accession','age','rep','sha256']],
                                                   validate='one_to_one')
    assert files.source.equals(files.sha256) and files.accession.nunique()==4
    lib={}
    for r in files.itertuples():
        p=CACHE/'single'/(r.accession+'_counts.parquet')
        assert hash_file(p)==r.output
        y=pd.read_parquet(p,filters=[('panel','=',panel)],use_threads=False).set_index('source_index').loc[d.source_index]
        assert np.array_equal(y.chrom,d.chrom) and np.array_equal(y.center,d.center)
        assert np.all(y.end-y.start==1001)
        for label in VERSIONS:
            lib[(r.age,r.rep,label)]=1.e6*y[label].to_numpy()/getattr(r,label)
    return lib


def scores(panel,d):
    lib=normal_counts(panel,d)
    p=read(PROG/'independent_measurements.tsv.gz')
    j=p[p.panel.eq(panel)].set_index('id').loc[panel+'_'+d.source_index.astype(str)]
    for field in COLUMNS:assert np.array_equal(j[field],d[field])
    assert np.isfinite(j[['P7_IP','P21_IP','P7_input','P21_input']]).all().all()
    assert np.allclose(j.P20_IP,d.d14.to_numpy(),rtol=1.e-5,atol=1.e-5)
    q=d[['chrom','center','source_index','d4','d8','d14','mid_bin','time_group']].copy()
    q['Zhao']=np.log2((q.d14+.05)/(q.d4+.05))
    q['Laas_IP']=np.log2((j.P21_IP.values+.01)/(j.P7_IP.values+.01))
    q['Laas_input']=np.log2((j.P21_input.values+.01)/(j.P7_input.values+.01))
    q['Laas']=q.Laas_IP-q.Laas_input
    q['Laas_strength']=np.log2((j.P21_IP.values+.01)*(j.P7_IP.values+.01))/2
    q['Zhao_strength']=np.log2((q.d14+.05)*(q.d4+.05))/2
    for version in VERSIONS:
        late=(lib['P60',1,version]+lib['P60',2,version])/2
        early=(lib['P7',1,version]+lib['P7',2,version])/2
        s=np.log2((late+.10)/(early+.10))
        if version==PRIMARY:
            q['Frank']=s
            q['Frank_P60']=late
            q['Frank_P7']=early
            q['Frank_strength']=np.log2((late+.10)*(early+.10))/2
            q['Frank_pc05']=np.log2((late+.05)/(early+.05))
            q['Frank_pc25']=np.log2((late+.25)/(early+.25))
            for i in [1,2]:
                q['Frank_rep'+str(i)]=np.log2((lib['P60',i,version]+.1)/(lib['P7',i,version]+.1))
                q['P60_'+str(i)]=lib['P60',i,version]
                q['P7_'+str(i)]=lib['P7',i,version]
        else:q['Frank_'+version]=s
    if panel=='frank':q['detected']=d.ac_frank
    return q


def tails(x,strata):
    y=x.groupby(strata).rank(method='average',pct=True)
    assert y.notna().all()
    return np.select([y.gt(.8),y.le(.2)],[1,-1],0)


def assignments(d):
    order=['Zhao','Frank','Laas','Laas_IP','Laas_input','Frank_rep1','Frank_rep2',
           'Frank_pc05','Frank_pc25','Frank_dedup0','Frank_dedup125','Frank_q75','Frank_all75']
    a={}
    for name in order:
        a[name]=tails(d[name],d.mid_bin)
        yield name,'quintiles',a[name]
    # Crossed extreme groups, then conditional rankings. These selections use only healthy references.
    for n,m in combinations(NAMES,2):
        yield n+'_vs_'+m,'discordant',np.where(a[n]+a[m]==0,a[n],0)
        yield n+'_and_'+m,'concordant',np.where(a[n]==a[m],a[n],0)
    for target in NAMES:
        for field in [x for x in NAMES if x!=target]+[target+'_strength']:
            z=d[field].groupby(d.mid_bin).rank(method='average',pct=True)
            strata=d.mid_bin*10+np.minimum(9,(z*10).astype(int))
            yield target,'given_'+field,tails(d[target],strata)
    if 'detected' in d:
        yield 'original','detection',np.select([d.detected=='Late',d.detected=='Early'],[1,-1],0)


def measure(signal,dna,u,v):
    a=signal[u].mean(axis=0);b=signal[v].mean(axis=0)
    assert (a>0).all() and (b>0).all()
    p=ORDER[['mark','stage','track','condition','batch']].copy()
    z=[p.assign(contrast=np.log2(a/b),method='ratio',label='chromatin'),
       p.assign(contrast=np.log2(signal[u]+.25).mean(0)-np.log2(signal[v]+.25).mean(0),method='average_log',label='chromatin')]
    for j,key in enumerate(CT):
        t=META[['stage','sample_id','condition','batch']].rename(columns={'sample_id':'track'}).copy()
        t['condition']=t.condition.map({'control':'ctrl','mutant':'mut'})
        t['batch']=SEX
        t['contrast']=dna[u,:,j].mean(0)-dna[v,:,j].mean(0)
        z.append(t.assign(mark=key,method='mean',label='evoC'))
    return pd.concat(z,ignore_index=True).reset_index(drop=True)


def test_scores(x):
    for (name,method),q in x.groupby(['mark','method']):
        stats={}
        for age,m in q.groupby('stage'):
            stats[age]=test(m.contrast.values,m.condition.eq('mut').to_numpy(),m.batch.astype(str).to_numpy())
            yield dict(mark=name,method=method,stage=age,**stats[age])
        for age in stats:
            if age!='adult' and 'adult' in stats:
                yield dict(mark=name,method=method,stage='adult_minus_'+age,**compare(stats,age,'adult'))


def combine(panel):
    d,signal,dna=fixed(panel)
    z=scores(panel,d)
    print(panel,'all',len(d),flush=True)
    correlations=[]
    for name in ['all','mid_active']:
        t=z if name=='all' else z[z.d8>=.15]
        cols=NAMES+['d8','Frank_rep1','Frank_rep2','P7_1','P7_2','P60_1','P60_2','Laas_input','Frank_strength']
        for i,j in combinations(cols,2):
            correlations.append(dict(panel=panel,region=name,n=len(t),first=i,second=j,rho=spearmanr(t[i],t[j]).statistic))
        if 'detected' in t:
            print(name,t.groupby('detected')[['Frank','Frank_rep1','Frank_rep2','Zhao','Laas']].median().round(3).to_string())
    use=z.d8>=.15
    z=z[use].reset_index(drop=True)
    q=signal[use];dna=dna[use]
    mask=ORDER.mark.isin(RETAIN).to_numpy()
    estimates=[];library=[];groups=[];level=[]
    for label,rule,y in assignments(z):
        u=y==1;v=y==-1
        if rule=='quintiles' and label=='Zhao':
            assert np.array_equal(y,z.time_group)
        assert not (u&v).any()
        header=dict(panel=panel,reference=label,rule=rule,high=u.sum(),low=v.sum())
        if min(u.sum(),v.sum())<30:
            print('omitting',header,flush=True)
            continue
        data=measure(q,dna,u,v)
        data=data[data.mark.isin(CT+RETAIN)].reset_index(drop=True)
        groups.append(z[['chrom','center','source_index']].assign(panel=panel,reference=label,rule=rule,value=y))
        for col in NAMES+['d8','d4','d14','Frank_P7','Frank_P60','Frank_strength','Zhao_strength','Laas_strength']:
            level.append(dict(**header,measure=col,mean_high=z.loc[u,col].mean(),mean_low=z.loc[v,col].mean(),
                              med_high=z.loc[u,col].median(),med_low=z.loc[v,col].median()))
        library.append(data.assign(**header))
        for result in test_scores(data):estimates.append({**header,**result})
    libs=pd.concat(library,ignore_index=True)
    direct=[]
    for i,j in combinations(NAMES,2):
        a,b=[libs[libs.reference.eq(k)&libs.rule.eq('quintiles')].reset_index(drop=True) for k in [i,j]]
        assert a[['track','method','mark']].equals(b[['track','method','mark']])
        diff=a.copy()
        diff['contrast']=a.contrast-b.contrast
        for result in test_scores(diff):direct.append(dict(panel=panel,first=i,second=j,**result))
    write(z,TAB/f'normal_{panel}_scores.tsv.gz',float_format='%.10g')
    pd.concat(groups,ignore_index=True).to_parquet(TAB/f'normal_{panel}_groups.parquet',index=False,compression='zstd')
    est=pd.DataFrame(estimates)
    show=est[(est.method!='average_log')&est.mark.isin(['ac','atac','focal_hmc','core_sum'])&est.stage.isin(['P12','adult'])]
    print(show.pivot(index=['reference','rule','high','low'],columns=['mark','stage'],values='delta').round(3).to_string(),flush=True)
    return est,libs,pd.DataFrame(direct),pd.DataFrame(level),pd.DataFrame(correlations)


if __name__=='__main__':
    parts=[combine(panel) for panel in ['lineage','frank']]
    for key,frames in zip(['effects','pools','comparisons','balance','correlations'],zip(*parts)):
        write(pd.concat(frames,ignore_index=True),TAB/f'normal_{key}.tsv.gz',float_format='%.10g')
