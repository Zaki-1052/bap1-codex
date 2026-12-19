# investigations/polycomb/code/me1_pca.py
"""Separate the aggregate H3K27me1 variation, composition and selection of differential regions."""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from helpers import TAB,R,read,write
from coding_contrasts import fixed_data


def metadata():
    total,s=fixed_data('me1')
    assert s.condition.tolist()==['ctrl']*4+['mut']*4
    assert s.rep.tolist()==[1,2,3,4]*2
    assert s.age.tolist()==['P63','P63','P78','P78']*2
    assert s.sex.tolist()==['male','female','male','male']*2
    s['stratum']=s.collection+'_'+s.sex
    design=s.groupby(['age','collection','sex','condition']).size().reset_index(name='libraries')
    paired=design.pivot(index=['age','collection','sex'],columns='condition',values='libraries')
    assert paired.ctrl.equals(paired.mut) and sorted(paired.ctrl.tolist())==[1,1,2]
    print(paired.to_string(),flush=True)
    write(design,TAB/'me1_balanced_collection.tsv')
    entries=[]
    for lab in s.itertuples(index=False):
        path=R/'investigations/fragments/results'/(lab.key+'_complete.json')
        original=json.loads(path.read_text())
        assert original['sha256']==lab.sha256 and original['label']==lab.label and original['autosomes']==lab.expected
        assert original['mapq30']==lab.map30
        labels=['source','raw_pairs','all_pairs','proper','autosomes','mapq30','median_length']
        entries.append(dict(key=lab.key,**{k:original[k] for k in labels}))
    return total,s.merge(pd.DataFrame(entries),on='key',validate='1:1')


def panel(total,s,which):
    d=read(TAB/('coding_references.tsv.gz' if which=='ref_raw' else 'coding_genes.tsv.gz'))
    d=d[d.reported if which=='ref_raw' else d.eligible].reset_index(drop=True)
    target=total[(total.scope==which)&(total['mode']=='map30')].set_index('id').loc[d.id]
    np.testing.assert_array_equal(target.bp,d.gene_bp if which=='ref_raw' else d.retained_bp)
    y=target[s.key].to_numpy(dtype='f8')
    norms=read(TAB/f'me1_{which}_offsets.tsv')
    size={'raw':np.ones(len(s))}
    for scale in ['depth','TMM']:
        p=norms[norms.model.eq(which+'_'+scale+'_main')].set_index('key').loc[s.key]
        np.testing.assert_array_equal(p.depth,s.map30)
        n=p.effective.to_numpy()
        size[scale]=n/np.exp(np.log(n).mean())
    positive=(y>0).all(axis=1)
    assert positive.sum()>1000
    z=np.log(y[positive])
    mr=np.median(z-z.mean(axis=1,keepdims=True),axis=0)
    size['median_ratio']=np.exp(mr)
    eligibility=y.sum(axis=1)>=15
    selected=(d.FDR.lt(.05)&d.Fold.notna()).to_numpy()
    if which=='ref_raw':
        assert selected.sum()==780
    effects=read(TAB/f'me1_{which}_estimates.tsv.gz')
    p=effects.loc[effects.model.eq(which+'_depth_main')].set_index('id').reindex(d.id)
    np.testing.assert_array_equal(eligibility,p.logFC.notna())
    sets={'all':np.ones(len(d),bool),'tested':eligibility,'archive':selected,
          'date_adjusted_calls':p.q.lt(.05).to_numpy()}
    return d,y,size,sets


def association(x,condition):
    return np.corrcoef(x,condition)[0,1]


def direction(v,anchor):
    sign=1 if association(v,anchor)>0 else -1
    return v*sign


def partition(matrix,s):
    y=matrix-matrix.mean(axis=1,keepdims=True)
    group=s.condition.eq('mut').to_numpy(dtype=float)
    age=s.age.eq('P78').to_numpy(dtype=float)
    female=s.sex.eq('female').to_numpy(dtype=float)
    c=np.column_stack([np.ones(len(s)),group,age,female])
    x=np.linalg.qr(c)[0]
    assert np.max(np.abs(x.T@x-np.eye(4)))<1.e-8
    scores=y@x
    portion=(scores**2).sum(axis=0)/np.sum(y**2)
    assert abs(portion[0])<1.e-8
    residual=y-scores@x.T
    # The first two terms are fully balanced. Sex after collection depends
    # exclusively on the sex contrast available at P63.
    coverage=1.-portion.sum()
    np.testing.assert_allclose(coverage,np.sum(residual**2)/np.sum(y**2),atol=1.e-9)
    return dict(genotype=portion[1],collection=portion[2],sex_after_collection=portion[3],
                residual=coverage),np.mean(np.abs(residual),axis=0)


def source_comparison(pc1,pc2):
    old=read(TAB/'figure_pca_points.tsv')
    v=old[old.archive.eq('v2')]
    # Colors fix group membership. The internal ordering of the four
    # same-color points is the one in the archived SVG, not a recovered ID.
    order=np.r_[4:8,0:4]
    ref=-v.x.to_numpy()[order]
    alt=-v.y.to_numpy()[order]
    p=np.column_stack([ref,alt]);u=np.column_stack([pc1,pc2])
    cc=[association(p[:,j],u[:,j]) for j in [0,1]]
    return dict(source_x=cc[0],source_y=cc[1])


def test_pca(y,s,labels,metrics,summaries,samples):
    # The local DiffBind implementation uses log2 after clipping <=1 to 1
    # before prcomp(t(values)). Ignore all-zero rows, whose centered variance is zero.
    x=y.T-y.mean(axis=1)[None,:]
    u,a,_=np.linalg.svd(x,full_matrices=False)
    assert np.isfinite(a).all() and a[0]>0 and a[1]>0
    np.testing.assert_allclose(a@a,np.sum(x**2),rtol=1.e-9)
    group=s.condition.eq('mut').to_numpy(dtype=float)
    age=s.age.eq('P78').to_numpy(dtype=float)
    pc1=direction(u[:,0]*a[0],group)
    pc2=direction(u[:,1]*a[1],age)
    total=a@a
    contribution,residual=partition(y,s)
    info=dict(**labels,n=len(y),pc1=a[0]**2/total,pc2=a[1]**2/total,
              rho1_group=association(pc1,group),rho2_group=association(pc2,group),
              rho1_collection=association(pc1,age),rho2_collection=association(pc2,age),
              full_sep_pc1=pc1[group==1].min()>pc1[group==0].max(),
              **contribution,**source_comparison(pc1,pc2))
    summaries.append(info)
    for i,r in s.iterrows():
        samples.append(dict(**labels,key=r.key,age=r.age,collection=r.collection,condition=r.condition,
                        sex=r.sex,rep=r.rep,pc1=pc1[i],pc2=pc2[i],mean_abs_residual=residual[i]))


def main():
    total,s=metadata()
    print(s[['key','condition','age','sex','rep','source','raw_pairs','autosomes','map30']].to_string(index=False),flush=True)
    summary=[];samples=[];properties=[];corr=[]
    for region in ['ref_raw','coding']:
        d,y,size,sets=panel(total,s,region)
        for j,r in s.iterrows():
            n=y[:,j]
            strongest=np.percentile(n,99)
            properties.append(dict(region=region,key=r.key,condition=r.condition,age=r.age,sex=r.sex,collection=r.collection,
                    raw_pairs=r.raw_pairs,retained=r.all_pairs,autosomes=r.autosomes,map30=r.map30,
                    distinct=r['unique'],median_length=r.median_length,route=r.source,
                    map30_fraction=r.map30/r.raw_pairs,unique_fraction=r['unique']/r.map30,reported_density=n.sum()/r.map30,
                    zeros=(n==0).sum(),median=np.median(n),p99=strongest,above_p99_fraction=n[n>=strongest].sum()/n.sum(),
                    assigned=n.sum(),molecule_weight=(n@n)/(n.sum()**2),**{'scale_'+k:v[j] for k,v in size.items()}))
        for norm,v in size.items():
            t=y/v[None,:]
            for name,flag in sets.items():
                z=t[flag]
                stamp=dict(scope=region,normalization=norm,selection=name)
                for change,values in [('log2',np.log2(np.maximum(1,z))),('log2p5',np.log2(.5+z)),('linear',z)]:
                    test_pca(values,s,dict(**stamp,transform=change),{},summary,samples)
                if norm in ['depth','TMM']:
                    model=np.log2(z+.5)
                    centered=model-model.mean(axis=1,keepdims=True)
                    for j,r in s.iterrows():
                        for k,tgt in s.iterrows():
                            if j>=k:
                                continue
                            corr.append(dict(**stamp,left=r.key,right=tgt.key,same_date=r.collection==tgt.collection,
                                    same_genotype=r.condition==tgt.condition,
                                    pearson=association(model[:,j],model[:,k]),
                                    residual=association(centered[:,j],centered[:,k]),
                                    euclidean=np.sqrt(np.mean((model[:,j]-model[:,k])**2))))
    m=pd.DataFrame(summary)
    print(m[(m['transform']=='log2')&(m.scope=='ref_raw')].round(4).to_string(index=False),flush=True)
    write(m,TAB/'me1_pca_summary.tsv')
    write(pd.DataFrame(samples),TAB/'me1_pca_samples.tsv')
    write(pd.DataFrame(properties),TAB/'me1_library_properties.tsv')
    write(pd.DataFrame(corr),TAB/'me1_library_correlations.tsv')


if __name__=='__main__':
    main()
