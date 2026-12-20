# reviews/synthesis_region_check/code/rank.py
"""Check a one-dimensional fixed-loading explanation of cross-assay correlations."""
import itertools
import numpy as np
import pandas as pd
from scipy.stats import t

from shared import ALL, panel, calculate, pilot_panel, emit

# Rows in the 2x2 correlation matrix. The first comparison is the primary challenge.
PAIRS=[('emseq_CAC','P13_change'),
       ('emseq_CAC','adult_change'),
       ('emseq_CAC','cov_change'),
       ('adult_ub_raw','P13_change'),
       ('adult_ub_raw','cov_change'),
       ('wgbs_CAC','P13_change'),
       ('wgbs_CAC_without3139','P13_change'),
       ('emseq_CAC_without3139','P13_change'),
       ('emseq_CC','P13_change')]

def screen(x,who):
    return x.loc[x[who+'_T_ctrl'].between(80,90)&x[who+'_share_ctrl'].between(5,15)]

def populations(z):
    yield 'all','F',z
    # This screen shares donors with the pilot but excludes the female CG donors.
    yield 'male_baseline','F',screen(z,'M')
    for selected,held in [('F1','F2'),('F2','F1')]:
        yield 'all',held,z
        yield 'other_female_baseline',held,screen(z,selected)
    # Same chromosomes supply their own megabase means. This is a descriptive
    # contrast between finer regional changes after removing the broad response.
    adequate=z.groupby(['chrom','mb']).start.transform('size').ge(20)
    sub=z.loc[adequate]
    cols=list(dict.fromkeys(itertools.chain.from_iterable(PAIRS)))+['F_T','F_share','F_H','F_M']
    centered=sub[cols]-sub.groupby(['chrom','mb'])[cols].transform('mean')
    yield 'within_1Mb','F',sub[['chrom']].join(centered)

def correlations(m):
    n=m[0,0]
    cov=m[1:,1:]-np.outer(m[1:,0],m[0,1:])/n
    sd=np.sqrt(cov.diagonal())
    assert (sd>0).all()
    return cov/np.outer(sd,sd)

def contrast(r,i,j):
    cross=r[np.ix_(i,j)]
    return [*cross.ravel(),np.linalg.det(cross)]

def check(z):
    rows=[]
    blocks=[]
    for setting,sex,x in populations(z):
        assert x.chrom.nunique()==19
        names=list(dict.fromkeys(itertools.chain.from_iterable(PAIRS)))+[sex+'_'+k for k in ['T','share','H','M']]
        y=x[names].to_numpy(dtype='float64')
        assert np.isfinite(y).all()
        mat=np.column_stack((np.ones(len(y)),y))
        parts={c:mat[x.chrom.eq(c)].T@mat[x.chrom.eq(c)] for c in ALL}
        all_sum=sum(parts.values())
        r=correlations(all_sum)
        np.testing.assert_allclose(r,np.corrcoef(y,rowvar=False),atol=1e-10)
        leave={c:correlations(all_sum-s) for c,s in parts.items()}
        per={c:correlations(s) for c,s in parts.items()}
        for a,b in PAIRS:
            i=[names.index(a),names.index(b)]
            for second in ['share','H','M']:
                j=[names.index(sex+'_'+k) for k in ['T',second]]
                target=contrast(r,i,j)
                jack=np.array([contrast(leave[c],i,j)[-1] for c in ALL])
                local=np.array([contrast(per[c],i,j)[-1] for c in ALL])
                half=t.ppf(.975,18)*jack.std()*np.sqrt(18)
                info=[setting,sex,a,b,second,len(x)]
                rows.append(info+target+[target[-1]-half,target[-1]+half,(local>0).sum(),local.min(),local.max()])
                for h,c in enumerate(ALL):
                    blocks.append(info+[c,int(parts[c][0,0]),jack[h],local[h]])
    common=['population','female_CG','predictor1','predictor2','second_outcome','bins']
    summary=pd.DataFrame(rows,columns=common+['r1_total','r1_second','r2_total','r2_second','det','genome_lo','genome_hi','positive_chrom','min_chrom','max_chrom'])
    detail=pd.DataFrame(blocks,columns=common+['chrom','n_chrom','other_chrom_det','this_chrom_det'])
    return summary,detail

if __name__=='__main__':
    x=calculate(panel())
    x=pilot_panel(x[x.valid])
    y,w=check(x)
    print(y[(y.predictor1.eq('emseq_CAC')&y.predictor2.eq('P13_change'))|
            (y.population.eq('all')&y.female_CG.eq('F')&y.second_outcome.isin(['share','H']))].round(5).to_string(index=False))
    emit(y,'response_rank.tsv')
    emit(w,'response_rank_chrom.tsv')
