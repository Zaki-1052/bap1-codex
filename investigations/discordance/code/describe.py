# investigations/discordance/code/describe.py
"""Unadjusted spatial contrasts and frozen-weight transfer."""
from panels import *

def load():
    reg=pd.read_parquet(TAB/'panel.parquet').set_index('row',drop=False)
    masks=pd.read_parquet(TAB/'support.parquet').set_index('row')
    assert masks.index.equals(reg.index)
    s=pd.read_parquet(TAB/'selections.parquet')
    assert np.array_equal(reg.loc[s.ref,'ref'],s.ref)
    w=pd.read_parquet(TAB/'weights.parquet')
    return reg,masks,s,w

def dna_table(zone):
    x=pd.read_parquet(TAB/f'dna_{zone}.parquet').set_index('row')
    return x.astype('f8')

def design(x,early=None,adult=None):
    # Assemble columns first. Chemical share is computed after averaging over loci.
    data={}
    for time,offset,which in [('P12',0,early),('adult',8,adult)]:
        subset=list(range(4)) if which is None else [which]
        for k in ['M','H','T']:
            for j in subset:
                for group,h in [('c',0),('m',4)]:
                    data[f'{time}_{k}_{group}{j}']=x[f'{k}{offset+j+h}']
    for k in CONTEXT:
        for gt in ['ctrl','mut']:data[k+'_'+gt]=x[k+'_'+gt]
    return pd.DataFrame(data,index=x.index)

def summarize(d):
    out={}
    for time in ['P12','adult']:
        col=[j for j in range(4) if f'{time}_M_c{j}' in d]
        for k in ['M','H','T','share']:
            m=[]
            for letter in ['c','m']:
                if k=='share':
                    H=np.column_stack([d[f'{time}_H_{letter}{j}'] for j in col])
                    T=H+np.column_stack([d[f'{time}_M_{letter}{j}'] for j in col])
                    assert np.min(T)>0
                    a=100*H/T
                else:
                    a=np.column_stack([d[f'{time}_{k}_{letter}{j}'] for j in col])
                m.append(a)
                out[f'{time}_{k}_{letter}']=a.mean(axis=1)
            out[f'{time}_{k}']=(m[1]-m[0]).mean(axis=1)
            for z,j in enumerate(col):out[f'{time}_{k}_{j}']=(m[1]-m[0])[:,z]
    for k in CONTEXT:
        out[k]=d[k+'_mut']-d[k+'_ctrl']
        out[k+'_c']=d[k+'_ctrl']
        out[k+'_m']=d[k+'_mut']
    return pd.DataFrame(out,index=d.index)

def original():
    r,ok,s,w=load()
    q=read(VERIFY/'assignments.tsv').set_index('column')
    ids=read(R/'investigations/acquisition/results/libraries.tsv').set_index('sample_id').offset
    out=[]
    baseline=[]
    for mask in ['main','distal','promoter','single','one_peak','strict','multi','full']:
        for key in ['group','rank']:
            kept=s[ok.loc[s.ref,mask].to_numpy()&s[key].isin(ACTIONS)]
            means=kept.groupby(['split',key])[['hold_ub','hold_ac','base_ub','base_ac','early_ub','early_ac','P12_ub','P12_ac']].mean()
            means['n']=kept.groupby(['split',key]).size()
            baseline.append(means.rename_axis(['split','group']).reset_index().assign(mask=mask,spec=key))
    write(pd.concat(baseline),TAB/'screening.tsv.gz')
    for z in ALL:
        x=dna_table(z)
        for mask in ['main','distal','promoter','single','one_peak','strict','multi','full']:
            if mask=='full' and z!='full':continue
            if z not in MAIN and mask!='multi':continue
            d=design(x.loc[ok[mask]])
            assert np.isfinite(d.to_numpy()).all()
            for key in ['group','rank']:
                kept=s[ok.loc[s.ref,mask].to_numpy()&s[key].isin(ACTIONS)]
                g=kept[['split',key,'ref']].join(d,on='ref').groupby(['split',key])
                means=g[list(d)].mean()
                size=g.size()
                # Preserve the old n>=20 safeguard on the sparsely populated Up/Up diagnostic.
                use=(size>=20)|(size.index.get_level_values(1)!="upup")
                mu=summarize(means.loc[use]).rename_axis(["split","group"])
                mu["n"]=size.loc[use].to_numpy()
                out.append(mu.reset_index().assign(zone=z,mask=mask,spec=key))
    f=pd.concat(out)
    f.to_parquet(TAB/'date_means.parquet',index=False)
    qf=f.groupby(['spec','mask','group','zone']).mean(numeric_only=True).reset_index().drop(columns='split')
    write(qf,TAB/'date_summary.tsv')
    print(qf[qf['mask'].eq('main')&qf.spec.eq('group')].set_index(['group','zone'])[['n','P12_T','adult_T_c','adult_T','adult_H','adult_share','CAC_c','CAC','CC']].round(3).to_string())
    out=[]
    for mask,zones in [('windows',MAIN),('profiles',ALL)]:
        for z in zones:
            x=dna_table(z)
            for a,y in w[ok.loc[w.row,mask].to_numpy()].groupby('assignment'):
                i=ids.loc[q.loc[a,'P12_control']]
                j=ids.loc[q.loc[a,'adult_control']]-8
                d=design(x.loc[ok[mask]],i,j)
                assert np.isfinite(d.to_numpy()).all()
                t=y.join(d,on='row')
                k=['comparison','group']
                wt=t.weight/t.groupby(k).weight.transform('sum')
                t[list(d)]=t[list(d)].multiply(wt,axis='index')
                m=summarize(t.groupby(k)[list(d)].sum())
                m['n']=t.groupby(k).size()
                m['mass']=t.groupby(k).weight.sum()
                out.append(m.reset_index().assign(mask=mask,zone=z,assignment=a))
    f=pd.concat(out)
    write(f,TAB/'matched_assignments.tsv.gz')
    qf=f.groupby(['comparison','mask','group','zone']).mean(numeric_only=True).reset_index()
    write(qf,TAB/'matched_summary.tsv')
    print(qf[qf['mask'].eq('windows')].set_index(['comparison','group','zone'])[['n','mass','P12_T','adult_T_c','adult_T','adult_H','adult_share','CAC_c','CAC','CC']].round(3).to_string())

if __name__=='__main__':original()
