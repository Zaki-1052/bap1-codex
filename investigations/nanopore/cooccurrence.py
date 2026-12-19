# investigations/nanopore/cooccurrence.py
"""Count the joint observed signs of strand effects, distinguishing ties and cross-mouse recurrence."""
import argparse
from time import monotonic
from itertools import product
from data import np,pd,AUTO,TAB,profiles,read,write
from design import read_chrom,predictor,sites,MAIN
from regions import SETS,SPLITS
from summarize import interval

CODES=['lower','equal','higher']
MICE=['CBM2','CBM3']
COMBINATIONS=[(i,j) for i,j in [(0,0),(1,1),(0,1),(1,0)]]


def signs(d,j,score):
    ix=np.flatnonzero(j)
    orientation=(score[ix]<0).astype('i4')
    counted=d['mouse'][ix].astype('i8')
    row=np.arange(len(ix))
    hi=counted[row,:,orientation,:]
    lo=counted[row,:,1-orientation,:]
    h1,h0=hi[:,:,0],lo[:,:,0]
    t1,t0=h1+hi[:,:,1],h0+lo[:,:,1]
    v1,v0=t1+hi[:,:,2],t0+lo[:,:,2]
    assert min(v1.min(),v0.min())>=10
    h=np.sign(h1*v0-h0*v1)
    s=np.sign(h1*t0-h0*t1)
    total=np.sign(t1*v0-t0*v1)
    forward=(h<0)&(s>0)
    opposite=(h>0)&(s<0)
    assert (total[forward]<0).all() and (total[opposite]>0).all()
    return ix,np.minimum(t1,t0).min(1),h,s


def collect():
    prof=profiles()
    rows=[]
    for c in AUTO:
        start=monotonic()
        d=read_chrom(c)
        support=sites(d,d['minimum']>=5)
        for label in ['TM','shifted_TM']:
            code=d['words'] if label=='TM' else d['shift']
            score=predictor(prof,code,'strand')[:,2]
            eligible=support&(np.abs(score)>=1)
            i,n,h,s=signs(d,eligible,score)
            groupid=d['region'][i]
            for tag,key in SETS:
                if tag not in MAIN:continue
                mask=d['groups'][tag,key][groupid]
                for depth in [1,5]:
                    valid=mask&(n>=depth)
                    vals={}
                    for hm,sm in COMBINATIONS:
                        q=h[valid,hm]
                        r=s[valid,sm]
                        name=MICE[hm] if hm==sm else 'H'+MICE[hm]+'_S'+MICE[sm]
                        count=np.bincount(3*(q+1)+(r+1),minlength=9).reshape(3,3)
                        assert count.sum()==valid.sum()
                        for a,b in product(range(3),repeat=2):
                            vals[f'{name}_H_{CODES[a]}_S_{CODES[b]}']=int(count[a,b])
                        vals[name+'_H_lower']=count[0].sum()
                        vals[name+'_S_higher']=count[:,2].sum()
                    q=h[valid]
                    r=s[valid]
                    vals['both_H_lower_S_higher']=np.sum(np.all((q<0)&(r>0),axis=1))
                    vals['both_H_higher_S_lower']=np.sum(np.all((q>0)&(r<0),axis=1))
                    vals['both_H_lower']=np.sum(np.all(q<0,axis=1))
                    vals['both_S_higher']=np.sum(np.all(r>0,axis=1))
                    rows.append(dict(chrom=c,group=tag,split=key,score=label,min_mod=depth,n=valid.sum(),
                                     strong=mask.sum(),tiles=len(np.unique(groupid[valid])),**vals))
        print(c,len(rows),round(monotonic()-start,2),flush=True)
        del d
    write(pd.DataFrame(rows),TAB/'cooccurrence_chrom.tsv.gz')


def summarize():
    d=read(TAB/'cooccurrence_chrom.tsv.gz',dtype={'split':str})
    result=[]
    for (tag,score,k),z in d.groupby(['group','score','min_mod']):
        splits=sorted(z.split.unique())
        assert splits in [['00'],SPLITS]
        ref=pd.MultiIndex.from_product([splits,AUTO])
        a=z.drop(columns=['group','score','min_mod']).set_index(['split','chrom']).reindex(ref)
        assert a.notna().all().all()
        values=a.values.reshape(len(splits),19,-1)
        full=values.sum(axis=1,keepdims=True)
        total=np.concatenate([full,full-values],axis=1)
        cols=list(a.columns)
        assert cols[:3]==['n','strong','tiles'] and total[:,:,0].min()>0
        denom=total[:,:,0]
        probabilities={key:100.*total[:,:,j]/denom for j,key in enumerate(cols[3:],3)}
        for label in [*MICE,'HCBM2_SCBM3','HCBM3_SCBM2','both']:
            probabilities[label+'_direction_difference']=(probabilities[label+'_H_lower_S_higher']-
                                                           probabilities[label+'_H_higher_S_lower'])
        for metric,value in probabilities.items():
            result.append(dict(group=tag,score=score,min_mod=k,metric=metric,
                               dyads_min=denom[:,0].min(),dyads_max=denom[:,0].max(),**interval(value)))
    z=pd.DataFrame(result)
    write(z,TAB/'cooccurrence.tsv.gz',float_format='%.10g')
    write(d.groupby(['group','score','min_mod','split'],as_index=False).sum(numeric_only=True),TAB/'cooccurrence_counts.tsv')
    panel=z[z.metric.isin(['both_H_lower_S_higher','both_H_higher_S_lower','CBM2_H_lower_S_higher',
             'CBM2_H_higher_S_lower','CBM3_H_lower_S_higher','CBM3_H_higher_S_lower']) &
             z.group.isin(['gain','loss','stable'])]
    print(panel.pivot(index=['group','score','min_mod'],columns='metric',values='value').round(3).to_string())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['all','summary'])
    if parser.parse_args().mode=='all':collect()
    summarize()
