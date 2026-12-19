# reviews/final/rna/amplitude.py
"""Cross-products of signed expression differences in disjoint sample strata.

The cross-product estimates the component of a genotype contrast shared by
two different biological comparisons. It is allowed to be negative.
"""
from common import *
from itertools import combinations
from scipy.stats import t
HERE=Path(__file__).resolve().parent
TAB=R/'investigations/rna/tables'
STAGES=['p12','adult']


def source(name):
    p=TAB/(name+'.tsv')
    print(p.name,hash_file(p),flush=True)
    return read(p,low_memory=False,quoting=3)


def regions():
    m=source('public_rnaseq_biology').set_index('accession')
    annot=source('gencode_vM10_genes_bed_coordinates').set_index('gene_id')
    a=source('salmon_all_estimated_gene_fragments').set_index('gene_id')
    assert a.index.is_unique and annot.index.is_unique and m.index.equals(a.columns)
    p=annot.loc[a.index]
    base=p.chrom.isin(AUTO)
    clean=base.copy()
    for df in blacklists().values():clean&=~overlap_mask(p,df)
    eligible={}
    for threshold in [10,20,50,100,500]:
        high=(a.loc[:,m.stage=='p12'].mean(1)>=threshold)&(a.loc[:,m.stage=='adult'].mean(1)>=threshold)
        eligible[f'genes{threshold}']=base&high
        if threshold==50:
            assert set(read(HERE/'common_counts.tsv').gene_id)==set(a.index[base&high])
            eligible['clean50']=clean&high
            eligible['protein50']=clean&high&p.biotype.eq('protein_coding')
    return m,p,eligible


def sets(md):
    col=['age_days','sex','birth_date','collection_date']
    info=[];by={}
    for age in STAGES:
        by[age]=[]
        for labels,part in md[md.stage==age].groupby(col):
            ctrl,mut=[part.index[part.condition.eq(k)].tolist() for k in ['ctrl','mut']]
            include=bool(ctrl and mut)
            name=f'P{labels[0]}_{labels[1]}'
            if include:by[age].append((name,ctrl,mut))
            info.append(dict(stage=age,group=name,used=include,control=','.join(ctrl),mutant=','.join(mut),
                          **dict(zip(col,labels,strict=True))))
        assert len(by[age])==(3 if age=='p12' else 5)
    assert len({k[0] for u in by.values() for k in u})==8
    write(pd.DataFrame(info),HERE/'strata.tsv')
    return by


def tables(md,annot):
    for age in STAGES:
        tag='salmon_p12_all_import' if age=='p12' else 'salmon_adult'
        q=source(tag+'_adjusted_normalized_counts').set_index('gene_id')
        assert set(q.columns)==set(md.index[md.stage==age])
        if age=='p12':early=q
    normalized=pd.concat([early,q],axis=1).reindex(index=annot.index,columns=md.index)
    yield 'DESeq',normalized,1.
    tpm=source('salmon_all_gene_tpm').set_index('gene_id')
    yield 'TPM',tpm.loc[annot.index,md.index],.1
    link=source('workbook_gene_label_annotation_updated_symbols').dropna(subset=['vM10_gene_id'])
    link=link[~link.vM10_gene_id.duplicated(keep=False)].set_index('original_workbook_label').vM10_gene_id
    assert link.index.is_unique
    parts=[]
    for stage in STAGES:
        x=source('p12_tads_genes' if stage=='p12' else 'adult_genes').set_index('gene_symbol')
        corr=source(stage+'_workbook_salmon_library_matches')
        assert corr.mutual_best.all()
        if stage=='p12':rename=dict(zip('young_'+corr.old_sample,corr.accession))
        else:rename=dict(zip(corr.workbook_sample,corr.expected_accession))
        assert set(rename.values())==set(md.index[md.stage==stage])
        v=x[list(rename)].rename(columns=rename)
        chosen=v.index.intersection(link.index)
        parts.append(v.loc[chosen].set_axis(link.loc[chosen].values))
    yield 'workbook',pd.concat(parts,axis=1).reindex(index=annot.index,columns=md.index),1.


def products(y,group):
    # Return one value per gene, without pooling genes before multiplication.
    earlier,later=[np.array(group[s]) for s in STAGES]
    out={}
    for stage,ix in zip(STAGES,[earlier,later]):
        z=y[:,ix]
        out[stage+'_square']=np.mean(z*z,axis=1)
        c=(z.sum(1)**2-(z*z).sum(1))/(len(ix)*(len(ix)-1))
        b=np.mean([y[:,i]*y[:,j] for i,j in combinations(ix,2)],axis=0)
        np.testing.assert_allclose(c,b,atol=1.e-10)
        out[stage+'_cross']=c
    out['shared']=y[:,earlier].mean(1)*y[:,later].mean(1)
    out['diff']=out['adult_cross']-out['p12_cross']
    out['interaction_energy']=out['adult_cross']+out['p12_cross']-2*out['shared']
    return pd.DataFrame(out)


def main():
    md,annot,eligible=regions()
    subsets=sets(md)
    report=[];checks=[];pairs=[]
    for key,table,shift in tables(md,annot):
        mat=table.dropna()
        assert mat.index.is_unique and mat.shape[1]==24 and np.isfinite(mat.values).all() and (mat.values>=0).all()
        print(key,len(mat),flush=True)
        x=np.log2(mat+shift)
        measured={};design={};j=0
        for stage,groups in subsets.items():
            design[stage]=[]
            for name,ctrl,mut in groups:
                measured[name]=x[mut].mean(1)-x[ctrl].mean(1)
                design[stage].append(j)
                j+=1
        delta=pd.DataFrame(measured)
        for panel,mask in eligible.items():
            d=delta[mask.loc[delta.index]]
            assert len(d)>300
            c=annot.loc[d.index].chrom.to_numpy()
            for transform in ['raw','centered','bounded']:
                y=d.to_numpy()
                if transform=='centered':y=y-y.mean(axis=0)
                if transform=='bounded':y=np.clip(y,-1.,1.)
                scores=products(y,design)
                mean=scores.mean()
                for metric in scores:
                    z=scores[metric].to_numpy()
                    omitted=np.array([z[c!=i].mean() for i in AUTO])
                    half=t.ppf(.975,18)*np.sqrt(18)*omitted.std()
                    report.append(dict(source=key,panel=panel,n=len(d),scale=transform,metric=metric,
                            mean=mean[metric],genome_lo=mean[metric]-half,genome_hi=mean[metric]+half))
                if panel=='genes50' and transform in ['raw','centered']:
                    for left,right in combinations(range(d.shape[1]),2):
                        pair=dict(source=key,scale=transform,n=len(d),left=d.columns[left],right=d.columns[right],
                            same_stage=(left<3)==(right<3),product=np.mean(y[:,left]*y[:,right]))
                        pairs.append(pair)
                    for j,col in enumerate(d.columns):
                        sub={age:[i for i in ix if i!=j] for age,ix in design.items()}
                        a=products(y,sub).mean()
                        checks.append(dict(source=key,scale=transform,omitted=col,n=len(d),**a.to_dict()))
        print(pd.DataFrame(report).query("source==@key and panel=='genes50' and scale=='raw'").round(5).to_string(index=False))
    for name,v in [('cross_products',report),('cross_strata',pairs),('stratum_influence',checks)]:
        write(pd.DataFrame(v),HERE/f'{name}.tsv',float_format='%.12g')


if __name__=='__main__':main()
