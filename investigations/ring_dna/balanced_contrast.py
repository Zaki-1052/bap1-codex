# investigations/ring_dna/balanced_contrast.py
"""Combine the two DNA directions and refitted genomic omissions without treating them as independent samples."""
from balance import *
from scipy.stats import t as student


def stats(full,j):
    assert j.shape==(19,len(full))
    h=student.ppf(.975,18)*np.sqrt((18/19)*np.sum((j-j.mean(0))**2,axis=0))
    return full-h,full+h


def main():
    a=read(TAB/'weights_omissions.tsv.gz')
    b=read(TAB/'refit_chromosomes.tsv.gz')
    rows=[];other=[]
    for panel,model in product(PANELS,REASONS):
        x=a[(a.panel==panel)&(a.model==model)]
        y=b[(b.panel==panel)&(b.model==model)]
        groups={}
        for g,q in x.groupby('comparison'):
            if not q.status.isin(['balanced','unweighted']).all():continue
            e=q.pivot(index='select',columns='outcome',values='difference')
            assert e.shape[0]==2
            v=e.mean(0)
            r=y[y.comparison.eq(g)]
            assert len(r)==38
            picks=r.groupby('omitted')[list(e)].mean().loc[AUTO].to_numpy()
            groups[g]=(e,v,picks,(r.balance!='balanced').sum() if model!='unweighted' else 0)
        assert set(['active','inactive','all_ring'])<=set(groups)
        for g1,g2,label in [('active','inactive','extra_in_active')]:
            p,q=groups[g1],groups[g2]
            groups[label]=(p[0]-q[0],p[1]-q[1],p[2]-q[2],p[3]+q[3])
        for g,(e,v,picks,weak) in groups.items():
            l,h=stats(v.to_numpy(),picks)
            for col in range(e.shape[1]):
                rows.append(dict(panel=panel,model=model,comparison=g,outcome=e.columns[col],
                       B2=e.iloc[0,col],B1=e.iloc[1,col],estimate=v.iloc[col],lo=l[col],hi=h[col],
                       n_subfits_flagged=int(weak)))
        # Compare on identical activity and ring test groups to the untreated, unweighted calculation.
        if model=='unweighted':
            m=read(TAB/'group_interaction.tsv.gz')
            for form in CHEM:
                u=m[(m.panel==panel)&(m.spec=='main')&(m.metric=='mean')&(m.region=='core')&
                    (m.mark==form)&(m.group=='difference')].adult.item()
                np.testing.assert_allclose(u,groups['extra_in_active'][1]['core_adult_'+form+'_d'],atol=1e-6)
    z=pd.DataFrame(rows)
    write(z,TAB/'paired_weights.tsv.gz',float_format='%.10g')
    print(z.query("panel=='ub' and outcome=='core_adult_total_d'").round(3).to_string(index=False))


if __name__=='__main__':main()
