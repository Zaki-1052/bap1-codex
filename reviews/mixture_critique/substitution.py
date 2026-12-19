# reviews/mixture_critique/substitution.py
"""What would a direct substitution calibrated only to panel A predict for B?"""
import numpy as np
from measurements import read,save,OUT
from heldout import BOOT


def main():
    x=read(OUT/'laas_chromosome_sums.tsv.gz')
    x=x[(x.mature==7)&(x.additional==False)&(x.coverage=='five')]
    columns=['ctrl','mut','Granule','P7','P21','P12']
    rows=[]
    for pct in [100,10]:
        measures=[]
        for s,z in x[x.pct==pct].groupby('screen'):
            pair=[]
            for arm in ['A','B']:
                table=z[z.arm==arm].set_index('chrom').loc[np.arange(1,20),['n',*columns]]
                draws=BOOT@table.values
                pair.append(draws[:,1:]/draws[:,:1])
            measures.append((str(s),np.stack(pair,axis=1)))
        measures.append(('mean',np.mean(np.stack([r[1] for r in measures]),axis=0)))
        for s,y in measures:
            d=y[:,:,1]-y[:,:,0]
            for base in ['Granule','ctrl']:
                for stage in ['P7','P21','P12']:
                    u=y[:,:,columns.index(stage)]-y[:,:,columns.index(base)]
                    assert np.all(u<0)
                    f=d[:,0]/u[:,0]
                    v=dict(observed_A=d[:,0],observed_B=d[:,1],exchange_A=u[:,0],exchange_B=u[:,1],
                           replacement_to_fit_A=f,predicted_B=u[:,1]*f,shortfall_B=d[:,1]-u[:,1]*f)
                    for name,values in v.items():
                        low,high=np.quantile(values[1:],[.025,.975])
                        rows.append(dict(pct=pct,screen=s,base=base,stage=stage,term=name,value=values[0],
                                      lower=low,upper=high,draws_f_above_1=(f[1:]>1).sum()))
    df=save(rows,'substitution.tsv')
    print(df[(df.screen=='mean')&(df.pct==100)].round(4).to_string(index=False))


if __name__=='__main__':main()
