# reviews/audit_primary/agreement.py
"""Observed per-CpG agreement of the two assays on the strong-score joint panel."""
from itertools import product
import numpy as np
import pandas as pd
from scipy.stats import t
from inputs import read_panel, save, screens, tsv


def repeatability(f,m):
    """Columns evoC and EM. Center within sex and subtract before multiplying."""
    f=f-f.mean(0)
    m=m-m.mean(0)
    within=(f*m).mean(0)
    cross=.5*(f[:,0]@m[:,1]+f[:,1]@m[:,0])/len(f)
    paired=.5*(f[:,0]@f[:,1]+m[:,0]@m[:,1])/len(f)
    diff=(f[:,0]-f[:,1])@(m[:,0]-m[:,1])/len(f)
    np.testing.assert_allclose(diff,within.sum()-2*cross,atol=1.e-9)
    return dict(evoC_between_sex=within[0],EM_between_sex=within[1],
                cross_assay_between_sex=cross,cross_assay_same_sex=paired,
                discrepancy_between_sex=diff)


def details(x,y):
    # Unit is a CpG with two held-sex observations in each technology.
    # Treat a numerical zero as a tie. Inputs are percentages, not fractions.
    sx=np.where(abs(x)<1.e-9,0.,np.sign(x))
    sy=np.where(abs(y)<1.e-9,0.,np.sign(y))
    neg=(sx<0)&(sy<0)
    pos=(sx>0)&(sy>0)
    opposite=sx*sy<0
    ties=sx*sy==0
    assert (neg|pos|opposite|ties).all()
    n=len(x)
    same=neg.sum()+pos.sum()
    valid=~ties
    p=(sx[valid]>0).mean()
    q=(sy[valid]>0).mean()
    counts=dict(sites=n,both_negative=neg.sum(),both_positive=pos.sum(),
                opposed=opposite.sum(),one_or_two_ties=ties.sum(),no_tie=valid.sum())
    rates=dict(evoC=x.mean(),EM=y.mean(),r=np.corrcoef(x,y)[0,1],
               sd_evoC=x.std(),sd_EM=y.std(),both_negative_frac=neg.mean(),
               both_positive_frac=pos.mean(),opposed_frac=opposite.mean(),
               tie_frac=ties.mean(),same_given_nonzero=same/valid.sum(),
               independent_nonzero=p*q+(1-p)*(1-q))
    rates["excess_nonzero"]=rates["same_given_nonzero"]-rates["independent_nonzero"]
    return counts,rates


def run():
    sites,lib,evo,n,em,x=read_panel()
    chrom=sites.chrom.str[3:].astype(int).values
    sign=np.sign(x[:,1])
    common=np.minimum.reduce([a.min(1) for a in n.values()]+[d.min(1) for _,d in em.values()])
    assigned=list(screens(lib))
    records=[]
    estimates=[]
    ref=tsv('evoc_strands/results/rates.tsv.gz')
    for d in [1,3]:
        by=[]
        for s in ['11','12','21','22']:
            i=np.flatnonzero(sites['tail'].values&sites['gain'+s].values&(abs(x[:,1])>=2)&(common>=d))
            diffs=[]
            for screen,sex,ids in assigned:
                if s!=screen:
                    continue
                change=[]
                for k in ids:
                    ev=100.*evo[k][i,:,2]/n[k][i]
                    ep=100.*em[k][0][i]/em[k][1][i]
                    change.append(np.column_stack([(a[:,0]-a[:,1])*sign[i] for a in [ev,ep]]))
                diffs.append(change[1]-change[0])
            assert len(diffs)==2
            ab=np.mean(diffs,axis=0)
            omit=[]
            for drop in range(20):
                counts,rates=details(*ab[chrom[i]!=drop].T)
                rates.update(repeatability(*(u[chrom[i]!=drop] for u in diffs)))
                if drop==0:
                    records.append(dict(depth=d,screen=s,**counts,**rates))
                omit.append(list(rates.values()))
            by.append(omit)
        avg=np.mean(by,axis=0)
        hw=t.ppf(.975,18)*np.sqrt(18)*avg[1:].std(axis=0)
        for j,metric in enumerate(rates):
            estimate=[avg[0,j],avg[0,j]-hw[j],avg[0,j]+hw[j]]
            if metric in ['evoC','EM']:
                field='T' if metric=='evoC' else 'EM'
                rule='joint'+str(d)
                prior=ref.query("group=='gain' and rule==@rule and method=='strong' and effect=='adult' and chemical==@field and side=='gap'")
                np.testing.assert_allclose(estimate,prior[['value','lo','hi']].to_numpy()[0],atol=1.e-8)
            estimates.append(dict(depth=d,metric=metric,mean=estimate[0],lo=estimate[1],hi=estimate[2]))
    save(pd.DataFrame(records),'agreement_sites.tsv')
    save(pd.DataFrame(estimates),'agreement.tsv')
    print(pd.DataFrame(records).round(4).to_string(index=False))
    print(pd.DataFrame(estimates).round(4).to_string(index=False))


if __name__=='__main__':
    run()
