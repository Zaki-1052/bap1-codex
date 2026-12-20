# synthesis/code/verify.py
"""Read-only numerical reconstruction from files in the download. No local laboratory tree."""
from pathlib import Path
import hashlib
import os
import sys
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr, t
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

if not __debug__:
    raise RuntimeError("Use ordinary Python without optimization.")
BASE=Path(__file__).resolve().parents[2]
SRC=BASE/'synthesis/data'
D=BASE/'investigations/discordance/results'
G=BASE/'investigations/gene_contacts/results'
AUD=BASE/'reviews/synthesis_gene_check/results'
CONTACT=BASE/'reviews/synthesis_contacts/results'
KEYS=['F1','F2','M1','M2']
FILES=set()


def read(path,cols=None):
    FILES.add(path)
    if path.suffix=='.parquet':
        return pd.read_parquet(path,columns=cols,use_threads=False)
    return pd.read_csv(path,sep='\t',usecols=cols)


def near(a,b,prec=2.e-6):
    np.testing.assert_allclose(np.asarray(a,dtype='f8'),np.asarray(b,dtype='f8'),
                               rtol=0,atol=prec,equal_nan=False)


def signed_interval(x):
    assert len(x)==20 and np.isfinite(x).all()
    h=t.ppf(.975,18)*np.sqrt(18.)*np.std(x[1:])
    return [x[0],x[0]-h,x[0]+h]


def figure_sources():
    file=SRC/'figure_sources.sha256'
    FILES.add(file)
    for line in file.read_text().splitlines():
        digest,path=line.split('  ',1)
        file=BASE/path
        assert file.resolve().is_relative_to(BASE)
        FILES.add(file)
        with file.open('rb') as f:
            assert hashlib.file_digest(f,'sha256').hexdigest()==digest,path
    print('Source hashes for all four figures match.')


def positions():
    expected=read(SRC/'position.tsv')
    df=read(D/'panel.parquet').set_index('row')
    masks=read(D/'support.parquet').set_index('row')
    a=read(D/'weights.parquet')
    a=a[(a.comparison=='raw_U')&masks.windows.loc[a.row].to_numpy()].copy()
    assert a.groupby('group').row.nunique().to_dict()=={'KR':761,'Ac':2733}
    b=read(D/'balance_w.parquet')
    b=b[(b['mask']=='main')&(b.spec=='group')&(b.model=='control')].copy()
    assert masks.main.sum()==13221 and masks.main.loc[b.row].all()
    assert b.groupby(['group','fold']).rot.nunique().eq(24).all()
    ass=read(BASE/'verification/regions/assignments.tsv').set_index('column')
    libs=read(BASE/'investigations/acquisition/results/libraries.tsv').set_index('sample_id')
    assert libs.offset.to_list()==list(range(16))
    lookup={nm:int(libs.at[q.adult_control,'offset'])-8 for nm,q in ass.iterrows()}
    for nm,q in ass.iterrows():
        assert libs.at[q.adult_mutant,'offset']==12+lookup[nm]
        assert libs.at[q.adult_control,'batch']!=q.adult_screen
    values={}
    for zone in ('core','mid','outer'):
        tab=read(D/f'dna_{zone}.parquet').set_index('row')
        assert tab.index.equals(df.index)
        for panel,w,columns in [('A',a,['group','assignment']),('B',b,['group','fold','rot'])]:
            for key,v in w.groupby(columns):
                group=key[0]
                if panel=='A':
                    rows=[lookup[key[1]]]
                else:
                    rows=[1-key[1],3-key[1]]
                for k in rows:
                    y=tab.loc[v.row,f'T{12+k}'].to_numpy(float)-tab.loc[v.row,f'T{8+k}'].to_numpy(float)
                    weights=v.weight.to_numpy() if panel=='A' else v.w.to_numpy()
                    ch=df.chr_n.loc[v.row].to_numpy()
                    total=np.bincount(ch,weights=weights*y,minlength=20)
                    mass=np.bincount(ch,weights=weights,minlength=20)
                    omissions=(total.sum()-total)/(mass.sum()-mass)
                    values.setdefault((zone,group,k),[]).append(omissions)
    for row in expected.itertuples():
        arms=row.comparison.split('_vs_')
        means=[]
        for g in arms:
            means.append(np.stack([np.mean(values[row.zone,g,k],axis=0) for k in range(4)]))
        diff=means[0] if len(means)==1 else means[0]-means[1]
        near(diff[:,0],[getattr(row,k) for k in KEYS])
        near(signed_interval(diff.mean(0)),[row.effect,row.lo,row.hi])
    print('Spatial effects, all four pool contrasts and chromosome intervals',len(expected))


def vector(z,prefix):
    return z[[prefix+str(i) for i in range(8)]].to_numpy(float)


def difference(a):
    return a[:,4:]-a[:,:4]


def average_windows():
    d=read(AUD/'direct_regions.parquet')
    q=d[d.test.eq('all')].copy()
    a,b=[q[q.arm.eq(k)].set_index('gene').sort_index() for k in ('inside','rest')]
    assert a.index.equals(b.index) and a.index.is_unique and len(a)==2351
    valid=np.logical_and.reduce([np.all(vector(d,'M')+vector(d,'H')>0,axis=1) for d in (a,b)])
    assert valid.sum()==2237
    age=read(SRC/'gene_age.tsv')
    comp=read(SRC/'gene_components.tsv')
    def evaluate(z,m,row):
        v=m.mean(1)
        near(m.mean(0),row[KEYS])
        p=z.chrom.str[3:].astype(int).to_numpy()
        series=np.array([v[p!=k].mean() for k in range(20)])
        lab=['effect','lo','hi'] if 'effect' in row else ['mean','ge_lo','ge_hi']
        near(signed_interval(series),row[lab])
    stages=[]
    for label,z in [('inside',a),('rest',b)]:
        h=difference(vector(z,'H'))
        p=difference(vector(z,'PH'))
        for stage,m in [('P12',p),('adult',h)]:
            row=age[(age['where']==label)&(age.stage==stage)].iloc[0]
            evaluate(z,m,row)
        stages.append([h,p])
        z=z.loc[valid]
        H,M,T=[vector(z,k) for k in 'HMT']
        S=H+M
        f=H/S
        # Symmetric product rule in absolute units before any aggregation.
        parts=dict(H=difference(H),T=difference(T),M=difference(M),F=100*difference(f),
                   H_amount=difference(S)*(f[:,:4]+f[:,4:])/2,
                   H_composition=difference(f)*(S[:,:4]+S[:,4:])/2)
        near(parts['H'],parts['H_amount']+parts['H_composition'])
        for term,val in parts.items():
            row=comp[(comp.arm==label)&(comp.metric==term)].iloc[0]
            evaluate(z,val,row)
    g,k=np.subtract(stages[0],stages[1]).mean(axis=1)
    dd=g.mean()-k.mean()
    variances=np.array([np.var(x,ddof=1)/4 for x in (g,k)])
    df=3*variances.sum()**2/np.dot(variances,variances)
    hw=t.ppf(.975,df)*np.sqrt(variances.sum())
    near([dd,dd-hw,dd+hw],[1.713,1.482,1.944],.0006)
    h1,h2=stages[0][0],stages[1][0]
    diag=lambda arr:arr.reshape(len(arr),2,2).mean(axis=1)
    positive=(diag(h1)>0)&(diag(h2)<0)
    opposite=(diag(h1)<0)&(diag(h2)>0)
    assert positive.all(1).sum()==502 and opposite.all(1).sum()==61
    print('Within gene',len(a),'defined share',valid.sum(),'age interaction',dd,dd-hw,dd+hw)


def shares(d):
    m,h,tot=[d[[f'{k}{j}' for j in range(8,16)]].to_numpy(float) for k in 'MHT']
    assert (m+h>0).all() and np.min(tot-h-m)>-1.e-4
    return {'T':difference(tot),'M':difference(m),'H':difference(h),'F':difference(100*h/(m+h))}


def between(x,y,w,gene):
    """Cross-covariance of group means versus all windows."""
    x=x-np.average(x,weights=w)
    y=y-np.average(y,weights=w)
    a=pd.DataFrame({'X':x,'Y':y,'gene':gene}).groupby('gene')[['X','Y']].mean()
    return (a.X@a.Y/len(a))/np.average(x*y,weights=w)


def grid_check(d,vals):
    n=d.groupby('gene').gene.transform('size')
    valid=n>=6
    z=d[valid]
    w=1./n[valid].to_numpy()
    assert len(z)==63547 and z.gene.nunique()==3020
    fig=read(SRC/'between_genes.tsv').set_index('mark')
    for name,a in vals.items():
        x=a[valid,::2].mean(1)
        y=a[valid,1::2].mean(1)
        measures=[]
        for i in range(20):
            use=z.chrom.to_numpy()!='chr'+str(i)
            measures.append(between(x[use],y[use],w[use],z.gene.to_numpy()[use]))
        near(signed_interval(np.array(measures)),fig.loc[name,['mean','lo','hi']])
    q=read(G/'scale_input.parquet')
    j=pd.MultiIndex.from_frame(d[['chrom','start']]).get_indexer(pd.MultiIndex.from_frame(q[['chrom','start']]))
    assert j.min()>=0 and len(j)==62567 and np.array_equal(q.gene,d.gene.to_numpy()[j])
    assert q.gene.nunique()==2922
    # Reconstruct the top and bottom fifth directly, without the exported pair roster.
    x=q.groupby('gene').ac20
    sz=x.transform('size')//5
    arms={'high':x.rank(method='first',ascending=False)<=sz,'low':x.rank(method='first')<=sz}
    assert not (arms['high']&arms['low']).any()
    extremes=read(SRC/'activity_extremes.tsv')
    for name,a in vals.items():
        z=pd.DataFrame(a[j],columns=KEYS)
        near(z[['F1','M1']].mean(axis=1),q[name+'1'])
        near(z[['F2','M2']].mean(axis=1),q[name+'2'])
        acc=[]
        for arm,flag in arms.items():
            y=z[flag].groupby(q.gene)[KEYS].mean()
            assert len(y)==2922
            row=extremes[(extremes.feature==name)&(extremes.side==arm)].iloc[0]
            near(y.mean(),row[KEYS])
            near(y.to_numpy().mean(),row.estimate)
            acc.append(y.mean(axis=1))
        if name=='T':
            gap=acc[0]-acc[1]
            assert (gap>0).sum()==2109 and (gap>1).sum()==1427 and (gap< -1).sum()==335
    print('Between and within genes in',len(d),'grid bins. Recovered all 4 variance partitions and both activity tails.')
    return q


def weighted_corr(v,mass):
    """Grouped weighted ranks via sorting a pandas index, including ties."""
    frame=pd.DataFrame({'z':v,'m':mass})
    freq=frame.groupby('z').m.sum()
    r=(freq.cumsum()-freq/2).reindex(v).to_numpy()
    return (r-np.average(r,weights=mass))/np.sqrt(np.average((r-np.average(r,weights=mass))**2,weights=mass))


def compare_triplets(d,vals):
    fields=['chrom','center','same','other','focal','partner']
    cols=[f'{age}_ctrl_M{j}_ice_area_{k}' for age in ['P13','adult'] for j in range(1,4) for k in ['same','other']]
    q=read(G/'triples.parquet',fields+cols)
    assert len(q)==311244 and q.focal.nunique()==3394 and (q.same+q.other==q.center*2).all()
    positions=pd.MultiIndex.from_arrays([d.chrom,d.start//5000])
    p=np.array([positions.get_indexer(pd.MultiIndex.from_arrays([q.chrom,q[k]])) for k in fields[1:4]])
    assert p.min()>=0 and d.n.min()>=10
    for idx,k in enumerate(['focal','focal','partner']):
        np.testing.assert_array_equal(d.gene.to_numpy()[p[idx]],q[k])
    obs=q[cols].to_numpy(float).reshape(-1,2,3,2).sum(axis=2)
    bands=[np.ones(len(q),bool),obs[:,0,0]>obs[:,0,1],obs[:,0,1]>obs[:,0,0],
           (obs[:,:,1]>obs[:,:,0]).all(axis=1),obs[:,0,1]>1.5*obs[:,0,0],(obs[:,:,1]>1.5*obs[:,:,0]).all(axis=1)]
    # In the primary ICE 3 x 3 analysis there are no exactly tied cutpoints.
    x=obs[:,0,0]
    y=obs[:,0,1]
    category=np.select([y>=2*x,y>=1.5*x,y>x,x<1.5*y,x<2*y],[0,1,2,3,4],default=5)
    fig=read(SRC/'contact_ranges.tsv')
    table=read(G/'ranks_grid.tsv')
    stats=read(G/'repeat_grid.tsv')
    n=0
    for key,take in list(zip(['all','same','other','both_other','P13_other15','both_other15'],bands))+[
                ('range'+str(i),category==i) for i in range(6)]:
        w=1./q.loc[take].groupby('focal').focal.transform('size').to_numpy()
        ix=p[:,take].T
        actual={}
        for k in ['F','T']:
            f=vals[k]
            b=np.column_stack([f[:,::2].mean(1),f[:,1::2].mean(1)])
            pairs=[]
            for i in range(2):
                a=b[ix[:,0],i]
                s,o=b[ix[:,1],1-i],b[ix[:,2],1-i]
                rank=weighted_corr(a,w)
                r1=np.average(rank*weighted_corr(s,w),weights=w)
                r2=np.average(rank*weighted_corr(o,w),weights=w)
                win=.5+.5*np.sign(abs(o-a)-abs(s-a))
                pairs.append((r1,r2,np.average(win,weights=w)))
            r1,r2,win=np.mean(pairs,axis=0)
            actual[k]=r1-r2
            ref=stats[(stats.group==key)&(stats.target==k)].set_index('stat')
            near([r1,r2,r1-r2,win],ref.loc[['rho_same','rho_other','rho_gap','closer'],'value'],2e-9)
            assert take.sum()==ref.rows.iloc[0]
            assert q.loc[take].focal.nunique()==ref.genes.iloc[0]
            if key.startswith('range'):
                row=fig[(fig.group==key)&(fig.target==k)].iloc[0]
                near([r1-r2,ref.loc['rho_gap','lo'],ref.loc['rho_gap','hi']],[row.value,row.lo,row.hi],2.e-9)
            n+=1
        if not key.startswith('range'):
            r=table[table.group==key].set_index('target')
            near([actual['F'],actual['T'],actual['F']-actual['T']],r.loc[['F','T','F-T'],'exact'])
    audit=read(BASE/'reviews/synthesis_partner_check/results/exact.tsv')
    for t0 in read(SRC/'contact_matched.tsv').itertuples():
        p=audit[(audit.selection=='strong')&(audit.matching=='lag')&(audit.favored==t0.favored)&(audit.target==t0.target)]
        assert len(p)==1
        near([t0.estimate,t0.lower,t0.upper],p[['estimate','lower','upper']].iloc[0])
    print('Matched genes, assignments, correlations and absolute closeness',n,'rows. Verified paired review figure values.')


def scale_model(d):
    terms=read(G/'scale_terms.tsv').set_index('set').features.to_dict()
    target=read(G/'scale_q2.tsv')
    source=read(G/'external.parquet')
    lab=read(G/'states.parquet')
    rna=read(G/'rna_5kb.parquet')
    libs=read(BASE/'investigations/contacts/results/rna_bin_libraries.tsv')
    x=d.copy()
    j=pd.MultiIndex.from_frame(d[['chrom','start']])
    for t0,keys in [(source,['ac10','ac14','ac20','adult_gc','P7_gc','P14_gc']),
                    (lab,['c_adult_ub','d_adult_ub','c_adult_ac','d_adult_ac','c_adult_atac','d_adult_atac'])]:
        y=t0.set_index(['chrom','start']).loc[j]
        near(y[keys],x[keys],2e-8)
    r=rna.set_index(['chrom','start']).loc[j,libs['sample']].to_numpy()
    cpm=1e6*r/libs.effective.to_numpy()
    obs=np.log2(.1+cpm[:,:7].mean(1))
    near(obs,x.RNA,1e-10)
    near(np.log2(.1+cpm[:,7:].mean(1))-obs,x.RNA_diff,1e-10)
    labels=['T1','T2','F1','F2']
    tests=['P12','lab_RNA','lab_ac','external_ac','granule','external','normal','normal_plus_A','full']
    features=sorted(set(sum((terms[k].split(',') for k in tests),[])))
    for k in features:
        if k.endswith('_sq'):
            x[k]=x[k[:-3]]**2
    q=x[features+labels].astype(float)
    m=q.groupby(x.gene).mean()
    between=m.loc[x.gene].reset_index(drop=True)
    dev=q-between
    genes=x[['gene','cc']].drop_duplicates().set_index('gene').loc[m.index].cc.to_numpy()
    counter=0
    for scale,data,c,w in [('within',dev,x.cc.to_numpy(),1/x.groupby('gene').gene.transform('size').to_numpy()),
                           ('between',m,genes,np.ones(len(m)))]:
        wt=np.asarray(w)
        y=data[labels].to_numpy()
        denom=((y-np.average(y,axis=0,weights=w))**2).T@wt
        scores={}
        for test in tests:
            a=data[terms[test].split(',')].to_numpy(float)
            a=a[:,a.std(0)>1e-8]
            out=np.full_like(y,np.nan)
            for h in range(1,20):
                train=c!=h
                st=StandardScaler().fit(a[train],sample_weight=w[train])
                fit=Ridge(alpha=.02*w[train].sum(),solver='cholesky').fit(st.transform(a[train]),
                     y[train,:][:,[1,0,3,2]],sample_weight=w[train])
                out[~train]=fit.predict(st.transform(a[~train]))
            score=1-((y-out)**2).T@wt/denom
            z=target[(target.level==scale)&(target.scope=='all')&(target.weight=='gene')&(target.test==test)]
            near(z.set_index('outcome').loc[labels,'score'],score,1.e-7)
            scores[test]=score
            counter+=len(labels)
        near(scores['full']-scores['normal_plus_A'],target[(target.level==scale)&(target.scope=='all')&
             (target.weight=='gene')&(target.test=='U_last')].set_index('outcome').loc[labels,'score'],1.e-7)
    print('Direct 19-fold fits from the scale panel, predicting the opposite DNA batch:',counter)


def supporting():
    s=read(CONTACT/'by_library.tsv')
    u=read(CONTACT/'preference.tsv')
    z=s[s.panel.eq('hub')&s.scheme.eq('balanced')&s.omit.eq('none')].copy()
    assert z.all_bins.eq(430).all() and z['sample'].nunique()==12
    for (age,band),d in z.groupby(['age','band']):
        raw=np.log2(d.observed/d.conditional)
        means=raw.groupby(d.genotype).mean()
        effect=100*(2**(means['mut']-means['ctrl'])-1)
        ref=u[(u.panel=='hub')&(u.comparison==age)&(u.band==band)]
        assert len(ref)==1
        near(ref.pct.iloc[0],effect)
        if band in ('long','trans'):
            assert raw[d.genotype=='mut'].max()<raw[d.genotype=='ctrl'].min()
    assert len(z)==48
    f=read(BASE/'reviews/synthesis_maturation/results/figure_samples.tsv')
    g=f.groupby('profile').mean(numeric_only=True)
    for c in ('core','D'):
        if c=='core':
            near(f.Ac-f.KR,f.core)
        else:
            near(f.core-f.outer,f.D)
    near([g.at['adult_M','core'],g.at['adult_C','core'],g.at['adult_M','D']-g.at['adult_C','D']],[15.54,.52,13.36],.006)
    table=read(D/'transfer_errors.tsv.gz')
    stats=read(D/'transfer_scores.tsv')
    ids=['method','target','model','block','position']
    block=table.groupby(ids)[['sst','sse_low','sse_high']].sum()
    assert len(block)==len(stats)==300
    near(((block.sse_low-block.sse_high)/block.sst),stats.set_index(ids).sort_index().delta,1.e-8)
    # Separate female outcomes and support for male controls and mutant pilots.
    fields=['valid','emseq_CAC','emseq_CC','wgbs_CAC','wgbs_CC','P13_change']+[k+str(i)
            for k in 'THM' for i in [8,9,12,13]]
    x=read(D/'regional.parquet',fields)
    pilot=x[x.valid].dropna()
    assert len(pilot)==85645
    yl=[]
    for i in (8,9,12,13):
        t0,h,m=[pilot[k+str(i)] for k in 'THM']
        yl.append(np.stack([t0,100*h/(m+h)],axis=1))
    arr=(yl[2]+yl[3]-yl[0]-yl[1])/2
    rr=np.corrcoef(np.column_stack([pilot.emseq_CAC,pilot.P13_change,arr]).T)[:2,2:]
    near(rr,[[.39190404,.00877907],[.03689119,.4393179]],1.e-7)
    near(np.linalg.det(rr),.17184659,1.e-7)
    group=pilot.emseq_CAC.rank(method='average',pct=True).to_numpy()>.99
    assert group.sum()==857 and sum((arr[:,0]>0)&(arr[:,1]<0)&group)==581
    print('Verified 48 Hi-C rows, maturity differences, 300 spatial ablations, and the disjoint 25 kb table.')


def main():
    figure_sources()
    positions()
    average_windows()
    data=read(G/'grid.parquet')
    v=shares(data)
    x=grid_check(data,v)
    compare_triplets(data,v)
    scale_model(x)
    supporting()
    records=[]
    for path in sorted(FILES):
        with path.open('rb') as f:
            records.append(hashlib.file_digest(f,'sha256').hexdigest()+'  '+path.relative_to(BASE).as_posix())
    file=SRC/'verify.sha256'
    if sys.argv[1:]==['--write-manifest']:
        file.write_text('\n'.join(records)+'\n')
    else:
        assert not sys.argv[1:]
        assert file.read_text().splitlines()==records
    print('PASS',len(FILES),'inputs',sum(f.stat().st_size for f in FILES),'bytes')


if __name__=='__main__':
    main()
