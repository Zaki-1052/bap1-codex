# investigations/nanopore/quality.py
"""Compare strand associations in independent low-modification and composition backgrounds.

Here dyads have equal weight. High- and low-H strata use adult laboratory control DNA.
The two external mice provide all outcomes. Only aggregate published human control
tables are available and this diagnostic cannot replace a calibration curve.
"""
import argparse
from time import monotonic
from data import np,pd,AUTO,TAB,profiles,LABELS,read,write
from design import read_chrom,sites,measurements,safe_ratio,predictor,MICE
from summarize import interval

OBS=['T','M','H','fail','nocall','different','deletion','depth']
K=len(OBS)
KEYS=['lowT','unmatched_lowH','unmatched_highH','matched_lowH','matched_highH','matched_difference','all']
LEVELS=['n','lab_T','lab_H']+[f'{m}_{s}_{v}' for m in MICE for s in ['plus','minus'] for v in OBS]


def accumulate(d):
    idx=np.flatnonzero(sites(d,d['minimum']>=5))
    code=d['words'][idx].astype('i4')
    raw=d['lab'][idx,8:12].astype('i4')
    den=raw[:,:,2]+raw[:,:,3]
    assert np.all(den>0)
    t=(raw[:,:,2]/den).mean(1)
    h=(raw[:,:,1]/den).mean(1)
    high=t>=.7
    hhi=high&(h>=.20)
    hlo=high&(h<=.03)
    low=t<=.03
    bins=np.clip(np.floor(np.round(t*20,10)).astype('i4')-14,0,5)
    subset=hhi|hlo
    bin_key=(code*6+bins)*2+hhi.astype('i4')
    measures=[]
    for j in range(2):
        x=measurements(d['mouse'][idx,j])[:,:,[0,1,2,5,6,7,8,4]].copy()
        x[:,:,:7]*=100
        measures.append(x.reshape(len(x),-1))
    y=np.column_stack([np.ones(len(idx)),100*t,100*h,*measures])
    assert len(LEVELS)==y.shape[1]
    def binning(key,z,n):
        return np.column_stack([np.bincount(key,weights=v,minlength=n) for v in z.T])
    cells=binning(bin_key[subset],y[subset],4096*6*2).reshape(4096,6,2,-1)
    low_sites=binning(code[low],y[low],4096)
    all_sites=binning(code,y,4096)
    return cells,low_sites,all_sites


def effects(data,profile,output):
    cells,low,full=data
    tally=cells[:,:,:,0]
    support=tally.min(axis=2)
    weights=safe_ratio(support[:,:,None],tally)
    equal=(cells*weights[:,:,:,None]).sum(axis=1)
    np.testing.assert_allclose(equal[:,0,0],equal[:,1,0],atol=1.e-8)
    np.testing.assert_allclose(equal[:,0,0],support.sum(1),atol=1.e-8)
    raw=cells.sum(axis=1)
    sets={'lowT':low,'all':full,'unmatched_lowH':raw[:,0],'unmatched_highH':raw[:,1],
          'matched_lowH':equal[:,0],'matched_highH':equal[:,1]}
    x=predictor(profile,np.arange(4096),'strand')[:,[0,1,2,6]]
    palindrome=np.arange(4096)==profile[1]
    output.extend([dict(background=tag,sample='reference',n=arr[:,0].sum(),motifs=(arr[:,0]>0).sum(),
                        lab_T=arr[:,1].sum()/arr[:,0].sum(),lab_H=arr[:,2].sum()/arr[:,0].sum())
                   for tag,arr in sets.items()])
    for tag,v in sets.items():
        total=v[:,0].sum()
        gram=(x.T*v[:,0])@x
        assert np.linalg.cond(gram)<100
        for j,mouse in enumerate(MICE):
            y=v[:,3:].reshape(4096,2,2,K)[:,j]
            delta=y[:,0]-y[:,1]
            mean=y.mean(axis=1)
            beta=np.linalg.solve(gram,x.T@delta)
            row=dict(background=tag,sample=mouse)
            for field,a in zip(OBS,mean.sum(0)/total):row['mean_'+field]=a
            row['mass_share']=100*row['mean_H']/row['mean_T']
            for i,feature in [(0,'A'),(2,'TM')]:
                select=np.abs(x[:,i])>=1
                sign=np.sign(x[select,i])
                n=v[select,0].sum()
                row[feature+'_strong_n']=n
                for field,a,b in zip(OBS,beta[i],sign@delta[select]/n):
                    row[feature+'_slope_'+field]=a
                    row[feature+'_gap_'+field]=b
            row['palindrome_n']=v[palindrome,0].sum()
            for field,a in zip(OBS,delta[palindrome].sum(0)/row['palindrome_n']):
                row['palindrome_'+field]=a
            output.append(row)


def main():
    prof=profiles()
    summaries=[]
    labels=[]
    for i,c in enumerate(AUTO):
        start=monotonic()
        d=read_chrom(c)
        aggregate=accumulate(d)
        labels.append(dict(chrom=c,highH=aggregate[0][:,:,1,0].sum(),lowH=aggregate[0][:,:,0,0].sum(),
                           lowT=aggregate[1][:,0].sum(),dyads=aggregate[2][:,0].sum()))
        summaries.append(aggregate)
        print(c,labels[-1],round(monotonic()-start,1),flush=True)
        del d
    write(pd.DataFrame(labels),TAB/'quality_support.tsv')
    totals=[sum(material) for material in zip(*summaries)]
    rows=[]
    for i,omit in enumerate(['all',*AUTO]):
        data=totals if not i else [u-v for u,v in zip(totals,summaries[i-1])]
        block=[]
        effects(data,prof,block)
        rows.extend(dict(omit=omit,**v) for v in block)
    write(pd.DataFrame(rows),TAB/'quality_omissions.tsv.gz',float_format='%.12g')
    # Provide the aggregate exact-motif strata without the much larger per-site measurements.
    np.savez_compressed(TAB/'quality_cells.npz',cells=totals[0],lowT=totals[1],all_sites=totals[2],
                        columns=LEVELS,words=prof[0],T_low=np.arange(70,100,5),classes=['lowH','highH'])


def summarize():
    raw=read(TAB/'quality_omissions.tsv.gz')
    out=[]
    for sample in [*MICE,'mice','reference']:
        if sample=='mice':
            x=raw[raw['sample'].isin(MICE)].groupby(['omit','background'],as_index=False).mean(numeric_only=True)
        else:x=raw[raw['sample'].eq(sample)].drop(columns='sample')
        stats={}
        for label,frame in x.groupby('background'):
            y=frame.drop(columns='background').set_index('omit').reindex(['all',*AUTO]).dropna(axis=1,how='all')
            assert y.notna().all().all() and len(y)==20
            stats[label]=y
        stats['matched_difference']=stats['matched_highH']-stats['matched_lowH']
        for label,y in stats.items():
            estimates=interval(y.to_numpy()[None])
            for j,var in enumerate(y.columns):
                out.append(dict(sample=sample,background=label,metric=var,
                                **{k:v[j] for k,v in estimates.items() if not k.startswith('split_')}))
    table=pd.DataFrame(out)
    counts=table.metric.isin(['motifs','n'])|table.metric.str.endswith('_n')
    table.loc[counts,['lo','hi']]=np.nan
    write(table,TAB/'quality.tsv',float_format='%.10g')
    show=table[(table['sample']=='mice')&table.metric.isin(['mean_T','mean_H','mass_share','TM_slope_H',
          'TM_slope_T','TM_slope_fail','TM_gap_H','TM_gap_T','A_slope_T','A_slope_fail','palindrome_H'])]
    print(show.pivot(index='background',columns='metric',values='value').round(3).to_string())


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['all','summary'])
    if ap.parse_args().mode=='all':main()
    summarize()
