# investigations/long_genes/crossover.py
"""Which part of the proxy partner-specific effect changes at 25 vs 100 kb?"""
from balance_split import *

TAGS=['lab100','lab25']
TARGET=['enh','gene','enh_gene','raw_enh','raw_gene','raw_enh_gene','PC1','ac','ub','mc','hmc','exons']


def evaluate_splits(t,a,plans,subset):
    results=[]
    impact=[]
    b=t[TAGS[0]]
    for train,values in plans.items():
        m=values['rotation_samples']
        rotations=values['rotation_weights']
        assert rotations.gid.equals(b.gid)
        for run,group in m.groupby('run'):
            w=rotations['rotation_'+str(run)].to_numpy()
            selected=w!=0
            assert np.isclose(w.sum(),0) and np.isclose(abs(w).sum(),2)
            for tag in TAGS:
                for key in TARGET:
                    assay=a[tag]['adult_'+key]
                    samples=group.loc[group.measure.eq(key.removeprefix('raw_'))].set_index('sample').loc[assay.labels]
                    wt=samples.role.eq('control')
                    mut=samples.role.eq('case')
                    assert np.all(assay.valid[selected]) and wt.sum()==mut.sum()
                    effect=assay.matrix[:,mut].mean(axis=1)-assay.matrix[:,wt].mean(axis=1)
                    unit=dict(subset=subset,train=train,evaluate=tag,rotation=run,metric=key)
                    stats=metrics(w,effect,b.chrom.to_numpy())
                    results.append(dict(**unit,effect=stats['summary'],min_drop=stats['min_drop'],max_drop=stats['max_drop'],
                                        **support(w)))
                    if key in ['enh','gene','enh_gene']:
                        impact.append(pd.DataFrame(dict(**unit,gid=b.gid[selected],name=b.name[selected],chrom=b.chrom[selected],
                                                       panel=b.panel[selected],weight=w[selected],log2=effect[selected],
                                                       contribution=w[selected]*effect[selected])))
    return pd.DataFrame(results),pd.concat(impact,ignore_index=True)


def main():
    t,a={},{}
    for tag in TAGS:t[tag],a[tag]=assemble(tag)
    u,v=[t[k] for k in TAGS]
    assert u.gid.equals(v.gid) and (u.panel==v.panel).all()
    same=u.main&v.main
    selections={'shared':same, 'clean_gene':same&~u.artifact}
    audit=u[['gid','name','chrom','panel','artifact','length']].copy()
    for tag in TAGS:
        for k in ['main','map_fraction','adult_enh_diff','adult_gene_diff','adult_exons_diff','adult_PC1_diff']:
            audit[tag+'_'+k]=t[tag][k]
    write(audit,TAB/'resolution_support.tsv.gz')
    print(pd.crosstab(u.panel,[u.main,v.main]))
    out=[]
    gains=[]
    fixed=[]
    for label,mask in selections.items():
        print(label,flush=True)
        sample={k:t[k].assign(main=mask) for k in TAGS}
        # Start and re-estimate weights on exactly the same set at each resolution.
        weights={tag:rotate(sample[tag],a[tag]) for tag in TAGS}
        table,impact=evaluate_splits(sample,a,weights,label)
        out.append(table)
        gains.append(impact)
        comparison={}
        l=mask&u.panel.eq('Brd')
        r=mask&u.panel.eq('Etv')
        comparison['same_uniform']=uniform(l,r)
        x=u[EXPRESSION+NORMAL].to_numpy(float)
        np.testing.assert_allclose(x,v[EXPRESSION+NORMAL].to_numpy(float),equal_nan=True)
        comparison['same_external']=entropy(x,l,r)
        for tag in TAGS:
            q,_=score(sample[tag],a[tag],comparison,only=TARGET)
            fixed.append(q.assign(subset=label,evaluate=tag))
    f=pd.concat(fixed)
    write(f,TAB/'resolution_common.tsv.gz')
    y=pd.concat(out)
    write(y,TAB/'resolution_rotations.tsv.gz')
    parts=pd.concat(gains)
    g=parts.groupby(['subset','train','evaluate','metric','chrom','gid','name','panel'],as_index=False)[['weight','log2','contribution']].mean()
    write(g,TAB/'resolution_influence.tsv.gz')
    summary=y.groupby(['subset','train','evaluate','metric'],as_index=False).agg(low=('effect','min'),high=('effect','max'),
        mean=('effect','mean'),ess1=('ess1','mean'),ess0=('ess0','mean'),min_drop=('min_drop','min'),max_drop=('max_drop','max'))
    write(summary,TAB/'resolution_summary.tsv')
    print(summary.pivot(index=['subset','train','evaluate'],columns='metric',values='mean').round(4).to_string(),flush=True)
    print(f.query("age=='adult'").pivot(index=['subset','design','evaluate'],columns='metric',values='estimate').round(4).to_string())
    print(summary.loc[summary.metric.eq('enh_gene')].round(4).to_string(index=False),flush=True)

if __name__=='__main__':main()
