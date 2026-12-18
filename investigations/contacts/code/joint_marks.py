# investigations/contacts/code/joint_marks.py
"""Relative precision and context for H2AK119ub and H3K36me2 associations."""
from common import *
from multi25 import metadata, CORE
from axes import benchmark, UK, K3, PC, SEQ, ADJUST
from rna_adjust import inputs,sets
from scipy.stats import spearmanr
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
U0='adult_ub_meanrank'
K0='adult_k36me2_meanrank'
MARKS=[UK,K3]
LEVELS=[U0,K0]
OUTCOMES=['adult_total_response','adult_fraction_response','emseq_CAC','wgbs_CAC','wgc_delta_pool']
NAMES=['U','K']

def source():
    d=inputs()
    p=pd.read_parquet(CACHE/'pilot_tests.parquet',use_threads=False)
    assert p[['chrom','start']].equals(d[['chrom','start']])
    for y in OUTCOMES[2:]: d[y]=p[y]
    raw=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean').reset_index(drop=True)
    tr,_,_=metadata()
    fields=[f'adult_k36me2_{g}_main_4' for g in ['ctrl','mut']]
    extras=[]
    for c,b in raw.groupby('chrom',sort=False):
        file=CORE/'regions/tiles'/f'{c}.parquet'
        x=pd.read_parquet(file,columns=['start',*fields],use_threads=False)
        assert np.array_equal(x.start,np.arange(len(x))*1000)
        sel=b.start.to_numpy()[:,None]//1000+np.arange(25)
        extras.append(pd.DataFrame(x[fields].to_numpy(dtype=float)[sel].mean(axis=1),columns=fields,index=b.index))
    raw=pd.concat([raw,pd.concat(extras).sort_index()],axis=1)
    assert raw[fields].notna().all().all()
    keep=raw.ncg.ge(10)
    assert raw.loc[keep,['chrom','start']].reset_index(drop=True).equals(d[['chrom','start']])
    groups={}
    for mark,signal,base in zip(['ub','k36me2'],MARKS,LEVELS,strict=True):
        t=tr[(tr.mark==mark)&tr.stage.eq('adult')].sort_values(['condition','replicate'])
        x=raw[t.track].rank(pct=True).loc[keep].to_numpy()*100.
        groups[signal]=np.split(x,2,axis=1)
        ctrl,mut=groups[signal]
        np.testing.assert_allclose(x.mean(axis=1),d[base],atol=1.e-8)
        np.testing.assert_allclose(mut.mean(axis=1)-ctrl.mean(axis=1),d[signal],atol=1.e-8)
    extra=raw[fields].rank(pct=True).loc[keep].to_numpy()*100.
    groups['k6']=[np.column_stack([g,extra[:,i]]) for i,g in enumerate(groups[K3])]
    return d,groups

def prepare(d,groups):
    # About the pair number 4 labels see ../../manifests/chromatin_tracks.tsv.
    x0=groups['k6'][0].mean(axis=1)
    x1=groups['k6'][1].mean(axis=1)
    d['k_all']=x1-x0
    d['k_all_level']=.5*(x0+x1)
    # Rank differences are bounded and depend on pooled rank at both extremes.
    # Retain main quadratic terms before adding cross-products.
    for field in MARKS+LEVELS+['k_all','k_all_level',PC]:
        d[field+'_sq']=d[field]**2
    for u in [UK,U0]:
        for k in [K3,K0,'k_all','k_all_level']:
            d[u+'_by_'+k]=d[u]*d[k]
    return d

def models(d):
    features=sets(d)[0]['RNA_all']
    c=[x for x in ADJUST if x not in LEVELS]+[PC,PC+'_sq']+features
    records={}; tests=[]
    for tag,k,k0 in [('primary',K3,K0),('six','k_all','k_all_level')]:
        base=c+[U0,k0,U0+'_sq',k0+'_sq']
        u=base+[UK]
        v=base+[k]
        j=u+[k]
        additive=j+[UK+'_sq',k+'_sq']
        inter=[f'{a}_by_{b}' for a in [U0,UK] for b in [k0,k]]
        common=additive+inter[:2]
        items={'U':u,'K':v,'both':j,'quadratic':additive,'background':common,
              'by_level':common+[inter[2]],'by_shift':common+[inter[3]],'both_interactions':common+inter[2:]}
        picks=[('U','both'),('K','both'),('both','quadratic'),('quadratic','background'),
               ('background','both_interactions'),('by_level','both_interactions'),('by_shift','both_interactions')]
        records.update({tag+'_'+a:b for a,b in items.items()})
        tests.extend([(tag+'_'+a,tag+'_'+b) for a,b in picks])
    return records,tests

def fit(d):
    recipes,tests=models(d)
    tables=[]; changes=[]
    for label,q in [('all',d),('marked',d[d.both]),('marked_AB',d[d.both&d.flip]),('other',d[~d.both])]:
        for y in OUTCOMES:
            z=q.loc[q[y].notna()].copy()
            print(label,y,len(z))
            m,i=benchmark(z,{y:y},recipes,tests)
            tables.append(m.assign(context=label))
            changes.append(i.assign(context=label))
    ts=pd.concat(tables);cs=pd.concat(changes)
    tsv(ts,'joint_marks_models.tsv');tsv(cs,'joint_marks_improvement.tsv')
    print(cs[(cs.context=='all')&(cs.model1.str.startswith('primary'))].pivot(index='model1',columns='outcome',values='delta_q2').round(5))

def projected_columns(d,groups):
    # Keep individual libraries so that variance can be estimated within each genotype.
    columns=[]
    for key in [UK,K3,'k6']: columns.extend(groups[key])
    return np.column_stack(columns+[d[OUTCOMES].to_numpy()])

def diagnostic(z,y,n,source):
    # G = observed covariance of average shifts. For each genotype, remove
    # tr(H X' X H)/(N_g - 1)/N_g to estimate the contribution of independent errors.
    # This assumes no assay-specific error is shared between genotypes or marks.
    u0=z[:,:6];u1=z[:,6:12]
    if source=='primary': v0=z[:,12:17];v1=z[:,17:22]
    else: v0=z[:,22:28];v1=z[:,28:34]
    def var(x): return np.mean(np.var(x,axis=1,ddof=1))/x.shape[1]
    fix=np.array([var(u0)+var(u1),var(v0)+var(v1)])
    means=np.column_stack([(u1-u0).mean(axis=1),(v1-v0).mean(axis=1)])
    gram=means.T@means/n
    local=means.T@y/n
    rel=1-fix/np.diag(gram)
    yy=y@y/n
    ans=[]
    for key,m in [('observed',gram),('adjusted',gram-np.diag(fix))]:
        full=np.block([[m,local[:,None]],[local[None,:],np.array([[yy]])]])
        eigen=np.linalg.eigvalsh(full).min()
        if eigen<=0:
            ans.append([key,*rel,eigen,*([np.nan]*8)])
            continue
        beta=np.linalg.solve(m,local)
        r2=local@beta/yy
        only=local**2/np.diag(m)/yy
        small=m[0,1]/np.sqrt(m[0,0]*m[1,1])
        ans.append([key,*rel,eigen,*beta,*only,small,r2,r2-only[1],r2-only[0]])
    return ans

def reliability(d,groups):
    v=projected_columns(d,groups)
    zlist=sets(d)[0]['RNA_all']
    marks_free=[x for x in ADJUST if x not in LEVELS]+[PC]
    recipes={'raw':[],'sequence':SEQ,'chromatin':marks_free,
             'chromatin_RNA':marks_free+zlist,'all_levels':marks_free+zlist+LEVELS}
    stats=[]
    for label,take in [('all',d.index),('marked_AB',d.index[d.both&d.flip])]:
        for num,out in enumerate(OUTCOMES):
            ind=take[d.loc[take,out].notna()]
            a=np.column_stack([v[ind,:34],v[ind,34+num]])
            for spec,cols in recipes.items():
                if cols:
                    x=d.loc[ind,cols].to_numpy(dtype=float)
                    x=(x-x.mean(axis=0))/np.maximum(1.e-9,x.std(axis=0))
                else: x=np.empty((len(ind),0))
                x=np.column_stack([np.ones(len(x)),x])
                beta=np.linalg.lstsq(x,a,rcond=None)[0]
                z=a-x@beta
                for src in ['primary','six']:
                    for row in diagnostic(z,z[:,-1],len(z),src):
                        stats.append([label,out,len(z),spec,src,*row])
    tab=pd.DataFrame(stats,columns=['context','outcome','bins','controls','K_set','variance','U_reliability','K_reliability',
        'min_eigen','U_beta','K_beta','U_single_r2','K_single_r2','UK_r','joint_r2','U_last_r2','K_last_r2'])
    tsv(tab,'joint_marks_precision.tsv')
    print(tab.query('outcome=="adult_total_response" and K_set=="primary"').round(4).to_string(index=False))

def include(d):
    rows=[]
    for k in [K0,K3]:
        band=pd.qcut(d[k],5,labels=False)+1
        ub=pd.qcut(d[UK],5,labels=False)+1
        for (a,b),g in d.groupby([band,ub]):
            for y in OUTCOMES:
                h=g[g[y].notna()]
                rows.append([k,a,b,y,len(h),h[K0].mean(),h[UK].mean(),h[K3].mean(),h[y].mean(),h[y].median(),
                             int(h[y].gt(0).sum()),int(h[y].gt(1).sum()),int(h[y].lt(-1).sum())])
    tsv(pd.DataFrame(rows,columns=['K_feature','K_quintile','U_quintile','outcome','n','K_level','U_delta','K_delta',
                                   'mean','median','n_increasing','n_gain_1','n_loss_1']),'joint_marks_grid.tsv')
if __name__=='__main__':
    info()
    d,groups=source()
    d=prepare(d,groups)
    fit(d)
    reliability(d,groups)
    include(d)
