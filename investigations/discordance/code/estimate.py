# investigations/discordance/code/estimate.py
"""Spatial associations using genotype differences at each site before comparing response groups."""
import numpy as np
import pandas as pd
from scipy import sparse,stats
from profiles import *
from balance import GROUPS

SUB=['mask','spec','model']
LABELS=SUB+['group','rot','fold']
CONTRASTS={'U_vs_neither':{'U':1,'neither':-1},'A_vs_neither':{'A':1,'neither':-1},
           'both_vs_A':{'both':1,'A':-1},'both_vs_U':{'both':1,'U':-1},'A_vs_U':{'A':1,'U':-1},
           'both_vs_neither':{'both':1,'neither':-1},
           'interaction':{'both':1,'U':-1,'A':-1,'neither':1}}
WINCON={'KR_vs_Ac':{'KR':1,'Ac':-1},'gain_vs_below':{'R_gain':1,'R_below':-1}}
FEMALE=['F1','F2','M1','M2']
BANDS=MAIN+['core_minus_outer','core_minus_mid','mid_minus_outer']

def score_matrix(df,r):
    # Rows represent one allocation, screen and group with and without each chromosome.
    key=df[LABELS].drop_duplicates().reset_index(drop=True)
    code=pd.MultiIndex.from_frame(key).get_indexer(pd.MultiIndex.from_frame(df[LABELS]))
    assert code.min()>=0
    j=r.index.get_indexer(df.row)
    assert j.min()>=0
    i=code*19+r.chr_n.to_numpy()[j]-1
    m=sparse.csr_matrix((df.w.to_numpy(),(i,j)),shape=(19*len(key),len(r)))
    mass=np.asarray(m.sum(axis=1)).reshape(len(key),19)
    np.testing.assert_allclose(mass.sum(1),1.,rtol=1e-7)
    den=np.column_stack([mass.sum(1),mass.sum(1)[:,None]-mass])
    assert den.min()>0
    return key,m,den

def calc(mat,den,df):
    raw=(mat@df.to_numpy('f8')).reshape(len(den),19,-1)
    # Omitted chromosomes do not change the selection or fitted weights.
    whole=raw.sum(axis=1,keepdims=True)
    ans=np.concatenate([whole,whole-raw],axis=1)/den[:,:,None]
    assert np.isfinite(ans).all()
    return {k:ans[:,:,j] for j,k in enumerate(df.columns)}

def metrics(data):
    # First two indices are allocation/group and deletion. Last is pool comparison.
    ans={}
    for stage,start in [('adult',8),('P12',0)]:
        v={}
        for k in ['T','M','H']:
            for h,g in [(0,'c'),(4,'m')]:
                v[k,g]=np.stack([data[k+str(i+start+h)] for i in range(4)],axis=-1)
        for g in ['c','m']:
            typed=v['H',g]+v['M',g]
            assert np.min(typed)>0
            v['share',g]=100*v['H',g]/typed
        for k in ['T','M','H','share']:
            ans[stage+'_'+k]=v[k,'m']-v[k,'c']
            ans[stage+'_'+k+'_ctrl']=v[k,'c']
    for k in ['T','M','H','share']:
        ans['interaction_'+k]=ans['adult_'+k]-ans['P12_'+k]
    for k in CONTEXT:
        ans[k]=(data[k+'_mut']-data[k+'_ctrl'])[:,:,None]
        ans[k+'_ctrl']=data[k+'_ctrl'][:,:,None]
    return ans

def read_designs():
    r,ok,s,w=load()
    d=pd.read_parquet(TAB/'balance_w.parquet')
    # Existing matched study used a single measured male or female pair per assignment.
    # Include each arm's normalization after the expanded mask.
    ww=w[ok.loc[w.row,'windows'].to_numpy()].copy()
    ww['mask']='windows'
    ww['spec']=ww.comparison
    ww['model']='frozen'
    ww['rot']=ww.assignment.str[1].astype(int)-1
    ww['fold']=ww.assignment.str[2].astype(int)-1+(ww.assignment.str[3]=='M').astype(int)*2
    ww['w']=ww.weight/ww.groupby(LABELS).weight.transform('sum')
    return r,d,ww

def means_for_pool(x,key,matched):
    """Choose outcomes from pools not used to select or balance an arm."""
    if x.shape[-1]==1:return np.broadcast_to(x,(len(key),20,4))
    f=key.fold.to_numpy()
    if not matched:return np.where((np.arange(4)[None,:]%2!=f[:,None])[:,None,:],x,np.nan)
    # In the old design, the two 'rot' values identify early screens, 'fold' gives
    # the sex and adult screen. P12 has its own evaluated suffix.
    return np.where((np.arange(4)[None,:]//2==f[:,None]//2)[:,None,:]&
                    (np.arange(4)[None,:]%2!=f[:,None]%2)[:,None,:],x,np.nan)

def panel(r,d,matched,zones):
    k,mat,den=score_matrix(d,r)
    codes=k[SUB+['group']].drop_duplicates().reset_index(drop=True)
    code=pd.MultiIndex.from_frame(codes).get_indexer(pd.MultiIndex.from_frame(k[SUB+['group']]))
    assert code.min()>=0
    avg=sparse.csr_matrix((np.ones(len(k)),(code,np.arange(len(k)))),shape=(len(codes),len(k)))
    results=[]
    for zone in zones:
        frame=dna_table(zone)
        assert frame.index.equals(r.index)
        raw=calc(mat,den,frame[[q+str(j) for q in ['T','H','M'] for j in range(16)]+[j+'_'+g for j in CONTEXT for g in ['ctrl','mut']]])
        fx=metrics(raw)
        for name,t in fx.items():
            if name.startswith('interaction_'):continue
            kk=k
            if matched and name.startswith('P12_'):
                # Preserve the four measured P12 pools by assigning the early suffix.
                kk=k.assign(fold=k.fold//2*2+k.rot)
            v=means_for_pool(t,kk,matched)
            good=np.isfinite(v)
            counts=avg@good.reshape(len(k),-1).astype('f8')
            assert counts.min()>0
            ans=(avg@np.where(good,v,0).reshape(len(k),-1)/counts).reshape(-1,20,4)
            for j,attr in enumerate(codes.itertuples()):
                results.append((attr.mask,attr.spec,attr.model,attr.group,zone,name,ans[j]))
    return results

def finish(values):
    frame=pd.DataFrame(values,columns=SUB+['group','zone','readout','values'])
    out=[]
    for key,h in frame.groupby(SUB):
        arms=list(h.group.unique())
        zones=list(h.zone.unique())
        tests={a:{a:1} for a in arms}
        for name,m in {**CONTRASTS,**WINCON}.items():
            if set(m)<=set(arms):tests[name]=m
        selection={z:{z:1} for z in zones}
        if 'outer' in zones:
            selection.update(core_minus_outer={'core':1,'outer':-1},mid_minus_outer={'mid':1,'outer':-1},core_minus_mid={'core':1,'mid':-1})
        d=h.set_index(['group','zone','readout'])['values'].to_dict()
        assay={k:{k:1} for k in h.readout.unique()}
        for k in ['T','M','H','share']:assay['age_'+k]={'adult_'+k:1,'P12_'+k:-1}
        for label,c in tests.items():
            for site,zs in selection.items():
                for metric,mix in assay.items():
                    term=lambda item:sum(c[g]*zs[z]*d[g,z,item] for g in c for z in zs)
                    stats_by_age=[term(item) for item in mix]
                    mu=sum(sign*val for sign,val in zip(mix.values(),stats_by_age,strict=True))
                    estimate=mu.mean(1)
                    se=np.std(estimate[1:])*np.sqrt(18)
                    v=estimate[0]
                    e=2.10092204024*se
                    ci0=ci1=np.nan
                    pools=[np.nan]*4
                    if metric.startswith(('adult_','P12_','age_')):
                        var=np.array([np.var(z[0],ddof=1)/4 for z in stats_by_age])
                        if len(mix)==1:pools=mu[0]
                        df=3*var.sum()**2/(var@var) if var.sum()>0 else 3
                        half=np.sqrt(var.sum())*(stats.t.ppf(.975,df) if len(mix)>1 else 3.182446305)
                        ci0=v-half
                        ci1=v+half
                    out.append((*key,label,site,metric,v,v-e,v+e,ci0,ci1,*pools))
    return pd.DataFrame(out,columns=SUB+['comparison','zone','outcome','effect','genome_lo','genome_hi','pool_lo','pool_hi',*FEMALE])

def main():
    r,d,w=read_designs()
    all_results=panel(r,d.loc[d['mask'].eq('full')],False,['full'])
    all_results+=panel(r,d.loc[~d['mask'].eq('full')],False,MAIN)
    all_results+=panel(r,w,True,MAIN)
    t=finish(all_results)
    write(t,TAB/'effects.tsv.gz',float_format='%.8g')
    q=t.loc[t.outcome.isin(['P12_T','adult_T','adult_T_ctrl','adult_M','adult_H','adult_share','CAC','CC'])&
            t.comparison.isin(GROUPS+['Ac','KR','R_gain','R_below'])&t.zone.isin(['core','mid','outer','full'])]
    q=q.pivot(index=SUB+['comparison','zone'],columns='outcome',values='effect')
    for u in [('main','group','control'),('distal','group','control'),('main','group','other_response'),
              ('distal','rank','control'),('windows','raw_U','frozen')]:
        print(u,'\n',q.loc[u].round(3).to_string())
    b=pd.read_parquet(TAB/'balance_checks.parquet')
    k=['n','ess','peak_weight','max_mismatch']+[f'{z}_{m}_{h}' for z in ['full','core','mid','outer'] for m in ['ub','ac'] for h in ['D','C']]
    held=b.groupby(SUB+['group'])[k].mean()
    write(held.reset_index(),TAB/'held_summary.tsv')
    print(held.loc[('main','group','control')].T.round(3))
    # Frozen weights require the original sex-specific selection labels.
    base=read(TAB/'matched_summary.tsv').query("mask=='windows'")
    for record in base.itertuples():
        for outcome in ['P12_T','adult_T','adult_H','adult_share','CAC']:
            hit=t[(t['mask']=='windows')&(t.spec==record.comparison)&(t.comparison==record.group)&(t.zone==record.zone)&(t.outcome==outcome)]
            assert abs(hit.effect.item()-getattr(record,outcome))<1.e-6
    print('Recovered all original-transfer means for P12 and adult T, H, share and protected CAC')
if __name__=='__main__':main()
