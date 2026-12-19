# investigations/nanopore/response_pairs.py
"""A direct comparison of dyads aligned or opposed to DNMT3A in the same 500 bp tile."""
from time import monotonic
import argparse
from data import np,pd,TAB,write,read,profiles,AUTO
from design import MICE,measurements,predictor
from regions import SPLITS
from phenotype import SETS,score_lab,OUTCOME
from summarize import interval
import tails

COUNTS=['base_tiles','base_dyads','high_available','low_available','high_used','low_used','cells','tiles','more','less']
COLS=['dA','dTM','ont_T','ont_H','orient_T','orient_H','orient_fail','orient_other_T','screen_P12','screen_adult',
      'ctrl_P12','ctrl_adult','mut_P12','mut_adult','normal','adult','young','interaction','adult_H','adult_M']


def values(d,idx,key,prof):
    seq=predictor(prof,d['words'][idx],'strand')
    orientation=np.sign(seq[:,0])
    scores=seq[:,[0,2]]*orientation[:,None]
    z=np.stack([measurements(d['mouse'][idx,j]) for j in [0,1]],axis=1)
    delta=100*(z[:,:,0,:]-z[:,:,1,:])*orientation[:,None,None]
    levels=100*z.mean(axis=2)
    x,_,lab=score_lab(d,idx,key)
    def get(name):
        return np.mean(lab[:,[OUTCOME.index(name+'_'+sex) for sex in ['F','M']]],axis=1)
    out=[get('total_'+n) for n in ['P12_ctrl','adult_ctrl','adult_mut','normal','adult','P12','interaction']]
    ctrl0,ctrl1,mut1,normal,late,early,interaction=out
    np.testing.assert_allclose(late,mut1-ctrl1,atol=1.e-9)
    for j,label in enumerate([*MICE,'mice']):
        if j<2:
            t=levels[:,j,0]
            h=levels[:,j,2]
            y=delta[:,j]
            other=delta[:,1-j,0]
        else:
            t=levels[:,:,0].mean(1)
            h=levels[:,:,2].mean(1)
            y=delta.mean(1)
            other=y[:,0]
        matrix=np.column_stack([scores,t,h,y[:,0],y[:,2],y[:,5],other,100*x[:,[0,2]],
                                ctrl0,ctrl1,ctrl0+early,mut1,normal,late,early,interaction,
                                get('H_adult'),get('M_adult')])
        assert np.isfinite(matrix).all() and matrix.shape==(len(idx),len(COLS))
        yield label,matrix


def pairs(g,z,spec):
    high=(z[:,0]>=1)&(z[:,4]>10+1.e-9)
    low=(z[:,0]>=1)&(z[:,4]<-10-1.e-9)
    if spec=='T10':code=g*10+np.clip(np.floor(z[:,2]/10+1.e-10).astype('i8'),0,9)
    else:code=g
    k,ix=np.unique(code,return_inverse=True)
    ncells=len(k)
    na=np.bincount(ix[high],minlength=ncells)
    nb=np.bincount(ix[low],minlength=ncells)
    ok=(na>0)&(nb>0)
    if not ok.any():
        result={k:0 for k in COUNTS}
        result.update(base_tiles=1+np.count_nonzero(np.diff(g)),base_dyads=len(g),
                      high_available=high.sum(),low_available=low.sum())
        result.update({tag+'_'+k:0. for tag in ['aligned','opposite','difference'] for k in COLS})
        return result
    def mean(use,n):
        data=np.column_stack([np.bincount(ix[use],weights=arr,minlength=ncells)[ok] for arr in z[use].T])
        return data/n[ok,None]
    lo=mean(low,nb)
    hi=mean(high,na)
    tile=k[ok]//10 if spec=='T10' else k[ok]
    starts=np.r_[0,np.flatnonzero(np.diff(tile))+1]
    w=np.diff(np.r_[starts,len(tile)])
    first=np.add.reduceat(hi,starts,axis=0)/w[:,None]
    second=np.add.reduceat(lo,starts,axis=0)/w[:,None]
    assert first[:,4].min()>10 and second[:,4].max()< -10
    gap=first-second
    result=dict(base_tiles=1+np.count_nonzero(np.diff(g)),base_dyads=len(g),high_available=high.sum(),low_available=low.sum(),
                high_used=na[ok].sum(),low_used=nb[ok].sum(),cells=ok.sum(),tiles=len(starts),
                more=(gap[:,COLS.index('adult')]>1.e-10).sum(),less=(gap[:,COLS.index('adult')]<-1.e-10).sum())
    for tag,data in [('aligned',first),('opposite',second),('difference',gap)]:
        result.update({f'{tag}_{q}':v for q,v in zip(COLS,data.sum(0))})
    return result


def collect():
    d=tails.get()
    prof=profiles()
    rows=[]
    for j,c in enumerate(AUTO,1):
        t=monotonic()
        idx=np.flatnonzero(d['chrom']==j)
        for key in SPLITS:
            for sample,z in values(d,idx,key,prof):
                for group in SETS:
                    mask=d['groups'][group,key][idx]
                    if not mask.any():continue
                    for spec in ['within','T10']:
                        val=pairs(d['region'][idx[mask]],z[mask],spec)
                        rows.append(dict(chrom=c,sample=sample,group=group,split=key,spec=spec,**val))
        print(c,len(rows),round(monotonic()-t,2),flush=True)
    write(pd.DataFrame(rows),TAB/'response_pairs_chrom.tsv.gz',float_format='%.12g')


def summarize():
    data=read(TAB/'response_pairs_chrom.tsv.gz',dtype={'split':str})
    obs=[]
    counts=[]
    for (sample,spec,group),z in data.groupby(['sample','spec','group']):
        a=z.drop(columns=['sample','spec','group']).set_index(['split','chrom'])
        b=a.reindex(pd.MultiIndex.from_product([SPLITS,AUTO]),fill_value=0)
        assert b.columns[:len(COUNTS)].tolist()==COUNTS
        mat=b.to_numpy().reshape(4,19,-1)
        total=mat.sum(axis=1,keepdims=True)
        for key,n in zip(SPLITS,total[:,0]):
            counts.append(dict(sample=sample,group=group,spec=spec,split=key,**dict(zip(COUNTS,n[:len(COUNTS)].astype(int)))))
        combined=np.concatenate([total,total-mat],axis=1)
        den=combined[:,:,b.columns.get_loc('tiles')]
        assert np.min(den)>0,(sample,spec,group)
        num=combined[:,:,len(COUNTS):]
        estimates=interval(num/den[:,:,None])
        for j,name in enumerate(b.columns[len(COUNTS):]):
            unit,measure=name.split('_',1)
            if sample=='mice' and measure=='orient_other_T':continue
            obs.append(dict(sample=sample,spec=spec,group=group,unit=unit,metric=measure,
                            **{k:v[j] for k,v in estimates.items()}))
    out=pd.DataFrame(obs)
    write(out,TAB/'response_pairs.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(counts),TAB/'response_pair_counts.tsv')
    q=out[(out.unit=='difference')&out['sample'].eq('mice')]
    print(q.pivot(index=['spec','group'],columns='metric',values='value').round(3).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['all','summary'])
    if p.parse_args().mode=='all':collect()
    summarize()
