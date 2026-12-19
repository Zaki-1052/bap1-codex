# investigations/polycomb/code/parmar_check.py
"""Check age and profile correspondence with named genes in Parmar et al. Fig. 8C."""
from coding_joint import association,fixed_data,annotation,PRIMARY
from anchors import *
from scipy.stats import spearmanr

def read_data(d,label):
    counts,profile=fixed_data(label)
    x=counts[counts.scope.eq('coding')&counts['mode'].eq('map30')].set_index('id').loc[d.id]
    np.testing.assert_array_equal(d.retained_bp,x.bp)
    rate=1.e6*x[profile.key].to_numpy()/profile.map30.to_numpy()[None,:]
    return pd.DataFrame(rate*1000/x.bp.to_numpy()[:,None],columns=profile.key,index=d.index),profile

def value_overlap(named):
    # The 9C sheet has no gene names. An exact multiset overlap can identify
    # reused numbers but cannot establish a position-by-position crosswalk.
    fig9=read(TAB/'parmar_9C.tsv.gz')
    selected=named[['me1_1','me1_2']].copy()
    selected['mean']=selected.mean(axis=1)
    assert selected.notna().all().all() and fig9.notna().all().all()
    records=[]
    for source,x in selected.items():
        first=x.value_counts()
        for target,y in fig9.items():
            second=y.value_counts()
            common=first.index.intersection(second.index)
            a=first.loc[common]
            b=second.loc[common]
            entries=dict(source=source,target=target,n_source=len(x),n_target=len(y),
                    distinct_source=len(first),distinct_target=len(second),
                    same_value_rows=x.isin(y).sum(),shared_values=len(common),
                    maximum_one_to_one=np.minimum(a,b).sum(),
                    unique_nonzero=((a==1)&(b==1)&(common!=0)).sum())
            records.append(entries)
    overlap=pd.DataFrame(records)
    write(overlap,TAB/'parmar_supplement_overlap.tsv')
    print(overlap.to_string(index=False),flush=True)


def main():
    a=read(TAB/'parmar_8C.tsv.gz')
    value_overlap(a)
    a=a[a.name.notna()&~a.name.duplicated(False)]
    g=annotation(PRIMARY)
    g=g[~g.ambiguous_symbol]
    d=g.merge(a,on='name',how='inner',validate='1:1')
    assert d.id.is_unique and len(d)>5000
    d['published']=d[['me1_1','me1_2']].mean(axis=1)
    d['published_rna']=d[['rna1','rna2']].mean(axis=1)
    measurements=[]
    for label in ['normal','me1','adult']:
        y,meta=read_data(d,label)
        measurements.append(y)
        if label=='normal':
            for k in ['P12','P94']:
                d[k]=y[meta.loc[meta.condition.eq(k),'key']].mean(axis=1)
        else:
            d[label+'_ctl']=y[meta.loc[meta.condition.eq('ctrl'),'key']].mean(axis=1)
    t=pd.concat([d,*measurements],axis=1)
    assert t.columns.is_unique
    body=read(TAB/'coding_normal_models.tsv.gz')
    result=body[body.model.eq(PRIMARY)].set_index('id')
    t['age_estimate']=t.id.map(result.logFC)
    t['age_q']=t.id.map(result.q)
    rows=[];omissions=[]
    for population,mask in [('overall',t.eligible),('whole',t.intact),('long',t.gene_bp.ge(100000))]:
        j=t[mask]
        for x in ['published','me1_1','me1_2','P12','P94','me1_ctl','published_rna']:
            for y in ['me1_1','me1_2','published_rna','me1_ctl','adult_ctl','P12','P94',*measurements[0].columns]:
                if x==y:continue
                v=j[j[x].notna()&j[y].notna()]
                k,_=association(v[x],v[y],v.chrom.to_numpy())
                rows.append(dict(pop=population,first=x,second=y,**k))
        print(population,len(j),flush=True)
    s=pd.DataFrame(rows)
    print(s[s['pop'].eq('overall')&s['first'].eq('published')][['first','second','n','pearson','rho','rho_low','rho_high']].round(3).to_string(index=False))
    write(s,TAB/'parmar_agreement.tsv')
    keep=['name','chrom','id','gene_bp','retained_bp','intact','published','me1_1','me1_2','rna1','rna2','published_rna',
          'me1_ctl','adult_ctl','P12','P94','age_estimate','age_q']+sum([m.columns.tolist() for m in measurements],[])
    write(t[keep],TAB/'parmar_remeasured.tsv.gz')
    print(t[t.name.isin(['Mctp1','Rims1','Syt1','Zbtb20','Lsamp','Drosha'])][keep[:17]].to_string(index=False))
if __name__=='__main__':main()
