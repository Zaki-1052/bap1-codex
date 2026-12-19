# investigations/polycomb/code/me1_check.py
"""Validate collection-specific changes, sample influences, normalization and cross-method agreement."""
import argparse

import numpy as np
import pandas as pd
from scipy.stats import spearmanr,t

from helpers import AUTO,TAB,read,write
from me1_pca import metadata,panel

NORMS=['depth','TMM']
DESIGNS=['main','group','collection','interaction','P63','P78']


def agreement(x,y,chrom):
    # Leave a whole autosome out, holding the assay fits and populations fixed.
    labels=np.unique(chrom)
    assert len(labels)>=5 and len(x)==len(y)==len(chrom)
    def stats(a,b):
        return np.array([np.corrcoef(a,b)[0,1],spearmanr(a,b).statistic,
                           np.mean(a*b>0),np.mean(np.abs(a-b)),np.mean(b-a)])
    point=stats(x,y)
    leave=np.stack([stats(x[chrom!=c],y[chrom!=c]) for c in labels])
    half=t.ppf(.975,len(labels)-1)*np.sqrt((len(labels)-1)/len(labels)*np.sum((leave-leave.mean(axis=0))**2,axis=0))
    rec={}
    for k,value,range0 in zip(['pearson','spearman','agreement','mean_abs','mean_shift'],point,half,strict=True):
        rec[k]=value
        rec[k+'_low']=value-range0
        rec[k+'_high']=value+range0
    return rec


def fits(d,scope):
    table=read(TAB/f'me1_{scope}_estimates.tsv.gz')
    assert not table.duplicated(['model','id']).any()
    source={}
    for key,v in table.groupby('model'):
        code=key.removeprefix(scope+'_')
        assert v.id.isin(d.id).all() and len(v)>10000
        source[code]=v.set_index('id').reindex(d.id).reset_index()
    return source


def compare_models(d,models,scope):
    contrasts=[]
    for n in NORMS:
        pairs=[(n+'_P63',n+'_P78'),(n+'_main',n+'_group'),(n+'_main',n+'_collection')]
        pairs.extend([(n+'_main',n+'_'+label) for label in ['P63','P78']])
        pairs.extend([(n+'_'+label,'archive') for label in ['main','group','P63','P78']])
        if n=='depth':
            pairs.extend([('depth_'+label,'TMM_'+label) for label in DESIGNS])
        for first,other in pairs:
            a=models[first]
            b=models[other]
            mask=a.logFC.notna()&b.logFC.notna()
            cols=['logFC','q']
            p=a.loc[mask,cols];q=b.loc[mask,cols]
            meta=dict(scope=scope,first=first,second=other,n_total=len(d),n_both=len(p),n_not_both=len(d)-len(p))
            x=p.logFC.to_numpy();y=q.logFC.to_numpy()
            both=p.q.lt(.05)&q.q.lt(.05)
            rec=dict(**meta,n_first=p.q.lt(.05).sum(),n_second=q.q.lt(.05).sum(),same_sign=(x*y>0).sum(),
                     both_selected=both.sum(),same_both=(both&(x*y>0)).sum(),reverse_both=(both&(x*y<0)).sum(),
                     median_first=np.median(x),median_second=np.median(y))
            contrasts.append(dict(**rec,**agreement(x,y,d.chrom.to_numpy()[mask])))
    return pd.DataFrame(contrasts)


def mean_density(y,s,offsets):
    # The four nominal pair indices identify assays and help diagnose influence.
    # Only the two P63 indices are uniquely defined by collection and sex.
    z=np.log2((y+.5)/offsets[None,:])
    a,b=np.split(z,2,axis=1)
    first=b[:,:2]-a[:,:2]
    second=b[:,2:]-a[:,2:]
    alternative=b[:,2:]-a[:,[3,2]]
    early=first.mean(axis=1)
    late=second.mean(axis=1)
    np.testing.assert_allclose(early,z[:,4:6].mean(axis=1)-z[:,:2].mean(axis=1),rtol=0.,atol=1.e-12)
    np.testing.assert_allclose(late,alternative.mean(axis=1),rtol=0.,atol=1.e-12)
    result=np.column_stack([first,second,alternative,early,late])
    # Differences smaller than round-off in a sum of four logs are ties.
    result[np.abs(result)<1.e-12]=0.
    return result


def selected_sets(truth,prefix):
    for name,v in truth.items():
        if name!='archive' and not name.startswith(prefix+'_'):
            continue
        code=name.removeprefix(prefix+'_')
        if code not in ['main','P63','P78','archive','group']:
            continue
        for sign,word in [(1,'gain'),(-1,'loss')]:
            mask=(v.q.lt(.05)&v.logFC.mul(sign).gt(0)).to_numpy()
            if mask.sum()==0:
                continue
            yield code,word,sign,mask


def confirmation(d,y,s,norms,models,scope):
    rows=[]
    for norm in NORMS:
        for selection,direction,sign,m in selected_sets(models,norm):
            # Apply the FDR-selected region set without a further denominator filter.
            # Count inadequate coverage in the target collection separately.
            stamp=dict(scope=scope,norm=norm,source=selection,direction=direction,selected=m.sum())
            for target in ['main','P63','P78','interaction']:
                v=models[norm+'_'+target]
                use=m&v.logFC.notna().to_numpy()
                z=sign*v.logFC[use].to_numpy()
                q=v.q[use].to_numpy()
                above=v.q_above_half[use].to_numpy()
                record=dict(**stamp,target=target,eligible=use.sum(),low_count=m.sum()-use.sum(),
                     same=(z>0).sum(),opposite=(z<0).sum(),same_above_half=(z>.5).sum(),opposite_above_half=(z<-.5).sum(),
                     same_sig=((z>0)&(q<.05)).sum(),opposite_sig=((z<0)&(q<.05)).sum(),
                     same_sig_half=((z>0)&(above<.05)).sum(),opposite_sig_half=((z<0)&(above<.05)).sum(),
                     median_signed=np.median(z) if len(z) else np.nan)
                rows.append(record)
    return pd.DataFrame(rows)


def arm_profile(d,y,s,norms,models,scope):
    rows=[]
    for norm in NORMS:
        for readout in ['raw',norm]:
            counts=mean_density(y,s,norms[readout])
            for selection,direction,sign,mask in selected_sets(models,norm):
                a=sign*counts[mask]
                first=a[:,:2];second=a[:,2:4];alt=a[:,4:6]
                rec=dict(scope=scope,definition=norm,scale=readout,source=selection,direction=direction,n=mask.sum(),
                     both_dates_positive=((a[:,6:]>0).all(axis=1)).sum(),both_dates_negative=((a[:,6:]<0).all(axis=1)).sum(),
                     all_nominal_positive=(a[:,:4]>0).all(axis=1).sum(),
                     all_alternate_positive=((first>0).all(axis=1)&(alt>0).all(axis=1)).sum(),
                     all_permitted_positive=(a[:,:6]>0).all(axis=1).sum(),
                     all_permitted_negative=(a[:,:6]<0).all(axis=1).sum())
                for i,label in enumerate(['P63_male','P63_female','P78_3','P78_4','P78_m3_c4','P78_m4_c3','P63','P78']):
                    rec[label+'_positive']=(a[:,i]>0).sum()
                    rec[label+'_median']=np.median(a[:,i])
                rows.append(rec)
    return pd.DataFrame(rows)


def omissions(d,s,models):
    rows=[];loci=[]
    for norm in NORMS:
        prior=models[norm+'_main']
        base=prior.logFC.to_numpy()
        z=np.column_stack([models[f'{norm}_omit{j}'].logFC.to_numpy() for j in range(1,9)])
        q=np.column_stack([models[f'{norm}_omit{j}'].q.to_numpy() for j in range(1,9)])
        sign=z*base[:,None]
        for y in ['gain','loss']:
            flag=prior.q.lt(.05).to_numpy()&(base>0 if y=='gain' else base<0)
            for j,r in s.iterrows():
                a=z[flag,j]
                same=sign[flag,j]>0
                other=sign[flag,j]<0
                change=np.abs(a-base[flag])
                rows.append(dict(norm=norm,direction=y,omitted=r.key,age=r.age,sex=r.sex,genotype=r.condition,
                        n=flag.sum(),kept=np.isfinite(a).sum(),same=same.sum(),reverse=other.sum(),
                        recovered=(same&(q[flag,j]<.05)).sum(),significant_reverse=(other&(q[flag,j]<.05)).sum(),
                        median_abs_shift=np.nanmedian(change),p95_abs_shift=np.nanquantile(change,.95)))
        selected=prior.q.lt(.05).to_numpy()
        for i in np.flatnonzero(selected):
            use=np.isfinite(z[i])
            assert use.any()
            delta=np.where(use,np.abs(z[i]-base[i]),-1.)
            most=np.argmax(delta)
            loci.append(dict(norm=norm,id=d.id.iat[i],name=d.name.iat[i],chrom=d.chrom.iat[i],
                     direction='gain' if base[i]>0 else 'loss',main=base[i],q=prior.q.iat[i],
                     eligible=use.sum(),same=(sign[i]>0).sum(),opposite=(sign[i]<0).sum(),
                     significant_same=((sign[i]>0)&(q[i]<.05)).sum(),maximum_change=delta[most],
                     influential=s.key.iat[most],minimum=np.nanmin(z[i]),maximum=np.nanmax(z[i])))
    write(pd.DataFrame(rows),TAB/'me1_omission_summary.tsv')
    write(pd.DataFrame(loci),TAB/'me1_omission_sites.tsv.gz')


def run(scope):
    total,s=metadata()
    d,y,norms,sets=panel(total,s,scope)
    profiles=fits(d,scope)
    profiles['archive']=d[['id','Fold','FDR']].rename(columns={'Fold':'logFC','FDR':'q'})
    agreements=compare_models(d,profiles,scope)
    confirmation_table=confirmation(d,y,s,norms,profiles,scope)
    arms=arm_profile(d,y,s,norms,profiles,scope)
    if scope=='coding':
        omissions(d,s,profiles)
    write(agreements,TAB/f'me1_{scope}_agreement.tsv')
    write(confirmation_table,TAB/f'me1_{scope}_validation.tsv')
    write(arms,TAB/f'me1_{scope}_directions.tsv')
    print(agreements[['first','second','n_both','n_first','n_second','both_selected','pearson','spearman','agreement']].round(4).to_string(index=False))
    print(confirmation_table.query("norm=='depth' and (source=='main' or (source=='P63' and target=='P78') or (source=='P78' and target=='P63'))").to_string(index=False))
    print(arms.query("definition==scale and source=='main'")[['definition','direction','n','both_dates_positive','all_nominal_positive','all_permitted_positive']].to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('scope',choices=['coding','ref_raw'])
    run(p.parse_args().scope)
