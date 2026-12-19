# investigations/sequence/contrasts.py
"""Direct differences between selected manifestations in the same assay and omission."""
from summarize import *
PAIRS=[
    ('ub_gain','ub_other'),('ub_loss','ub_other'),('ub_gain','ub_loss'),
    ('ac_loss','ac_gain'),('ring_gain','ring_other'),('atac_loss','atac_gain'),('P20_high','P20_low'),
    ('gain','loss'),('gain','stable'),('loss','stable'),
    ('gain_both','gain_neither'),('loss_both','loss_neither'),
    ('gain_ac_loss','gain_ac'),('loss_ac_loss','loss_ac'),('loss_ac_loss','gain_ac_loss'),
    ('loss_ac','gain_ac'),('gain_both','loss_both'),('gain_both','loss_ac_loss'),
    ('gain_k4','gain_ring'),('loss_k4','loss_ring')
]


def calc_pair(stage):
    d,unused=sets(stage)
    items=[]
    rows=[]
    for left,right in PAIRS:
        for k,a in d.items():
            if k[-1]!=left:continue
            other=k[:-1]+(right,)
            if other not in d:continue
            b=d[other]
            info=dict(zip(KEYS,k),other=right)
            m0,n0=assemble(a)
            m1,n1=assemble(b)
            if sorted(a)!=sorted(b) or sorted(a) not in [['00'],ORDER] or min(n0['cells_min'],n1['cells_min'])<200:continue
            info.update(n0)
            info.update({'other_'+key:v for key,v in n1.items()})
            terms0,x=coefficients(m0,k[1])
            terms1,y=coefficients(m1,k[1])
            assert terms0==terms1
            if k[0]=='lab':
                result,ignore=lab_report(info,terms0,x-y,sorted(a))
            else:
                result,ignore=public_report(info,terms0,x-y)
            items.append(result)
    wide=pd.concat(items,ignore_index=True)
    write(wide,TAB/f'{stage}_contrasts.tsv.gz',float_format='%.10g')
    sel=wide.query("version=='primary' and outcome in ['H','total'] and effect in ['adult','adult_ctrl','Li39','Gu_a1'] and "
                   "feature in ['A','TM','B','D1','mean'] and model in ['common','level']")
    print('direct comparisons',len(items),len(wide))
    print(sel.pivot(index=['source','spec','group','other','effect','outcome'],columns='feature',values='value').round(3).to_string())


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('stage')
    calc_pair(p.parse_args().stage)
