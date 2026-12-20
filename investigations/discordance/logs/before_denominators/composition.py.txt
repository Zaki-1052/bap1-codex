# investigations/discordance/code/composition.py
"""Exact amount/composition decomposition and disjoint-sample contributions to Δ5mCG."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from regions import R, TAB, MASK, AUTO, KEY, read, write, overlap_mask, hash_file
from common import OUT
COORD=R/'reviews/final/coordinates'
NONCG=R/'investigations/noncg/results'
LINK=R/'investigations/cohorts/results/deep_EM_evoC.tsv'
SAMPLES=read(R/'investigations/acquisition/results/libraries.tsv').query("stage=='adult'")
ORDER=SAMPLES.sample_id.to_list()
assert SAMPLES.sex.tolist()==['female']*2+['male']*2+['female']*2+['male']*2
assert SAMPLES.batch.tolist()==[1,2]*4 and SAMPLES.condition.tolist()==['control']*4+['mutant']*4

def source(unit):
    z=read(COORD/f'adult_{unit}.tsv.gz',low_memory=False)
    z=z.loc[z.eligible].copy()
    assert z.row_id.is_unique
    lab=read(COORD/f'adult_{unit}_effects.tsv.gz')
    tables={k:lab.pivot(index='row_id',columns='mark',values=k) for k in ['call','effect']}
    z=z.set_index('row_id',drop=False)
    assert set(z.index)==set(tables['effect'].index)
    data={}
    for k,name in [('mc','M'),('hmc','H'),('modc','T')]:
        num=z[[sample+'_'+k for sample in ORDER]].to_numpy(float)
        den=z[[sample+'_total_c' for sample in ORDER]].to_numpy(float)
        assert den.min()>0 and np.all((num>=0)&(num<=den))
        data[name]=100*num/den
        delta=data[name][:,4:]-data[name][:,:4]
        np.testing.assert_allclose(delta.mean(axis=1),tables['effect'].loc[z.index,k],atol=1e-6)
        z['call_'+name]=tables['call'].loc[z.index,k]
    z['start']=z.zero_based_start
    z['end']=z.exclusive_end
    z['width']=z['end']-z['start']
    z['clean_v2']=~overlap_mask(z,MASK)
    z['low_depth']=den.min(axis=1)<100
    S=data['M']+data['H']
    assert np.min(data['T']-S)>-1.e-8
    frac=np.divide(data['H'],S,out=np.full_like(S,np.nan),where=S>0)
    z['defined']=np.all(S>0,axis=1)
    z['strong']=(S.min(axis=1)>=20)&~z.low_depth
    z['oppose']=z.call_M.eq(1)&z.call_H.eq(-1)
    if unit=='genes':
        assert z.oppose.sum()==5559
        # Identify other coding spans, including ones ineligible for the evoC comparison.
        genes=read(OUT/'genes.tsv.gz').query("gene_type=='protein_coding'")
        assert genes.gene_id.is_unique
        check=genes.set_index('gene_id').loc[z.gene_id]
        assert np.array_equal(z[KEY],check[KEY])
        z['isolated']=~check.overlapping_gene.to_numpy()
    # S is the typed sum. Do not silently assign ambiguous modified calls to 5mCG.
    delta={a:f[:,4:]-f[:,:4] for a,f in {**data,'S':S,'F':100*frac}.items()}
    delta['amount']=(1-.5*(frac[:,4:]+frac[:,:4]))*delta['S']
    delta['composition']=-.5*(S[:,4:]+S[:,:4])*delta['F']/100
    i=z.defined.to_numpy()
    np.testing.assert_allclose((delta['amount']+delta['composition'])[i],delta['M'][i],atol=1e-10)
    sums={term+str(k):v[:,k] for term,v in delta.items() for k in range(4)}
    z=pd.concat([z,pd.DataFrame(sums,index=z.index)],axis=1)
    cols=['row_id',*KEY,'width','Annotation','call_M','call_H','call_T','oppose','clean_v2','defined','strong','corrected_sites']
    if unit=='genes':cols+=['gene_id','name','isolated']
    return z[cols+list(sums)].reset_index(drop=True)

def avg(z,name,which=(0,1,2,3)):
    return z[[name+str(i) for i in which]].mean(axis=1,skipna=False).to_numpy()

def categorical(z,unit):
    sets={'all':z.defined,'legacy_opposing':z.oppose&z.defined,'all_clean':z.defined&z.clean_v2,
          'opposing':z.oppose&z.defined&z.clean_v2, 'depth':z.strong&z.clean_v2}
    if unit=='genes':
        sets.update(short=z.width.lt(10000),long=z.width.ge(50000),long_clear=z.width.ge(50000)&z.isolated)
    else:
        for k in ['Up','Down','Invariant']:
            sets[k]=z.Annotation.eq('K119ub_'+k)
            sets[k+'_depth']=sets[k]&z.strong
    for k,use in sets.items():
        if k not in ['all','legacy_opposing']:use=use&z.clean_v2
        if k=='all':use=pd.Series(True,index=z.index)
        if k=='legacy_opposing':use=z.oppose
        if k=='opposing':use=z.oppose&z.clean_v2
        yield k,z.loc[use&z.defined],int(use.sum())

def values(z,test):
    return {k:avg(z,k,test) for k in ['M','H','S','T','F','amount','composition']}

def pair_cov(z,p=0,q=1):
    # Pool contrasts from separate batches (0 versus 1), reversed for chemical cross-products.
    left=(0,2) if p==0 else (0,1)
    right=(1,3) if p==0 else (2,3)
    a=values(z,left)
    b=values(z,right)
    assert not set(left)&set(right)
    v={}
    for k in ['M','H','S','T','amount','composition']:
        v['sq_'+k]=a[k]*b[k]
        v['centered_'+k]=(a[k]-np.mean(a[k]))*(b[k]-np.mean(b[k]))
    v['cross']=a['amount']*b['composition']+a['composition']*b['amount']
    v['MH']=.5*(a['M']*b['H']+b['M']*a['H'])
    v['joint_M_amount']=.5*(a['M']*b['amount']+b['M']*a['amount'])
    v['joint_M_composition']=.5*(a['M']*b['composition']+b['M']*a['composition'])
    np.testing.assert_allclose(v['sq_M'],v['sq_amount']+v['sq_composition']+v['cross'],atol=1e-9)
    return v

def jack(x,chrom):
    mass=np.bincount(chrom,minlength=20)[1:]
    out={}
    for key,y in x.items():
        assert np.isfinite(y).all()
        s=np.bincount(chrom,weights=y,minlength=20)[1:]
        out[key]=np.r_[s.sum()/len(y),(s.sum()-s)/(len(y)-mass)]
    return out

def summaries(z,unit):
    table=[]
    for label,d,n in categorical(z,unit):
        assert len(d)>100
        c=d.chrom.str[3:].astype(int).to_numpy()
        v=values(d,range(4))
        vals=jack({**v,**pair_cov(d)},c)
        vals['sex_amount']=jack({'sex_amount':pair_cov(d,p=1)['sq_amount']},c)['sex_amount']
        vals['sex_composition']=jack({'sex_composition':pair_cov(d,p=1)['sq_composition']},c)['sex_composition']
        vals['squared_gap']=vals['sq_composition']-vals['sq_amount']
        assert np.all(np.abs(vals['M']-vals['amount']-vals['composition'])<1e-7)
        for measure,y in vals.items():
            half=2.100922*np.std(y[1:])*np.sqrt(18)
            single=tuple(avg(d,measure,[j]).mean() for j in range(4)) if measure in v else [np.nan]*4
            table.append([unit,label,n,len(d),measure,y[0],y[0]-half,y[0]+half,*single])
    return pd.DataFrame(table,columns=['unit','group','before','n','metric','mean','genome_lo','genome_hi','F1','F2','M1','M2'])

def split_test(x,unit):
    out=[]
    for k,d,n in categorical(x,unit):
        if k not in ['all_clean','Up','Down','Invariant','long_clear','long','short']:continue
        for split,g1,g2 in [('batch',[0,2],[1,3]),('sex',[0,1],[2,3])]:
            for train,test in [(g1,g2),(g2,g1)]:
                x0=values(d,train)
                for limit in [0.,1.]:
                    select=(x0['M']>limit)&(x0['H']< -limit)
                    e=d.loc[select]
                    if len(e)==0:raise ValueError((unit,k,split,train,limit))
                    obs=values(e,test)
                    for m,v in obs.items():
                        out.append(dict(unit=unit,group=k,selection=split,training=','.join(map(str,train)),minimum=limit,n=len(e),tested=len(d),
                                        metric=m,mean=np.mean(v),median=np.median(v),pos=np.sum(v>0),neg=np.sum(v<0),
                                        above1=np.sum(v>1),below1=np.sum(v< -1),
                                        still_joint=np.sum((obs['M']>0)&(obs['H']<0))))
    return pd.DataFrame(out)

def main():
    items=[]
    splits=[]
    for unit in ['genes','peaks']:
        z=source(unit)
        print('read',unit,len(z),z.defined.sum(),z.clean_v2.sum())
        items.append(summaries(z,unit))
        splits.append(split_test(z,unit))
        z.to_parquet(TAB/f'{unit}_chemistry.parquet',index=False,compression='zstd')
    summary=pd.concat(items)
    cross=pd.concat(splits)
    write(summary,TAB/'composition.tsv',float_format='%.10g')
    write(cross,TAB/'composition_splits.tsv')
    print(summary[summary.metric.isin(['M','H','S','T','amount','composition','sq_M','sq_amount','sq_composition','cross',
                                      'joint_M_amount','joint_M_composition','sex_amount','sex_composition'])].pivot(
          index=['unit','group','before','n'],columns='metric',values='mean').round(3).to_string())
    print(cross[(cross.selection=='batch')&cross.minimum.eq(0)].pivot(index=['unit','group','training','n','tested'],
          columns='metric',values='mean').round(3).to_string())
if __name__=='__main__':main()
