# investigations/nanopore/sensitivity_table.py
"""Collect the prespecified alternatives on identical labels. Print every variant, including sparse ones."""
from data import np,pd,write,read,TAB

def main():
    frames=[]
    for stage in ['core','support','specificity']:
        c=read(TAB/(stage+'_slopes.tsv.gz'))
        c=c[c['sample'].eq('mice')&c.model.eq('common')&c.predictor.isin(['A','TM'])&
            c.outcome.isin(['H','T','share_weighted','share','valid','failed','composition','amount'])&
            c.group.isin(['all','gain','loss','stable','gain_ac_loss','loss_ac_loss','gain_both'])]
        frames.append(c)
    d=pd.concat(frames,ignore_index=True)
    assert not d.duplicated(['kind','group','predictor','version','outcome']).any()
    write(d,TAB/'sensitivities.tsv.gz',float_format='%.10g')
    for kind in ['dyad','strand']:
        x=d[(d.kind==kind)&d.group.isin(['stable','gain','loss'])]
        keep=(x.predictor.eq('A')&x.outcome.eq('T'))|(x.predictor.eq('TM')&x.outcome.isin(['H','share_weighted']))
        y=x[keep].pivot(index='version',columns=['predictor','outcome','group'],values='value')
        print(kind,'full set',y.round(3).to_string(),flush=True)
        losses=x[(x.group=='loss')&x.predictor.eq('TM')&x.outcome.isin(['H','share_weighted'])]
        print(losses[['version','outcome','value','lo','hi','dyads_min','dyads_max']].round(3).to_string(index=False))

if __name__=='__main__':main()
