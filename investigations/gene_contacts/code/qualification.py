# investigations/gene_contacts/code/qualification.py
"""Direct age contrasts, matched support and numerical threshold checks."""
from inputs import save,read,TARGET
from local_contrasts import load,KEYS,CHEM
from strength import interval
from similarity import load as contact_panel,preferences,vote,weights,estimate
from resolution import np,pd


def resample(q,name,group):
    assert q.gene.is_unique
    c=q.cc.to_numpy()
    n=np.bincount(c)[1:]
    assert n.min()>0
    out=[]
    for k in ['T','H','M','F','control_T','control_H','P_T','P_H','ac20','ac10','d_adult_ub','d_adult_ac']:
        d=q[k].to_numpy()
        v=np.bincount(c,weights=d)[1:]
        a=np.r_[d.mean(),(d.sum()-v)/(len(d)-n)]
        out.append([name,group,len(d),k,*interval(a),int(sum(d>0)),int(sum(d<0))])
    return out


def direct():
    s,adult,young=load()
    z=read(TARGET/'selection_pairs.parquet')
    z=z[z.scope.eq('all')]
    for c,k in zip(['i','j'],['hi_start','lo_start'],strict=True):
        assert s.loc[z[c],'gene'].to_list()==z.gene.to_list() and s.loc[z[c],'start'].to_list()==z[k].to_list()
    def matrix(y,cols):
        info=s[['P_T','P_H','ac20','ac10','d_adult_ub','d_adult_ac']].copy()
        for key in CHEM:
            x=adult[key]
            ctrl=x[:,cols].mean(1)
            info[key]=x[:,4+cols].mean(1)-ctrl
            if key in 'TH':
                info['control_'+key]=ctrl
        gap=info.iloc[y.i].to_numpy()-info.iloc[y.j].to_numpy()
        return pd.DataFrame(gap,columns=info.columns).groupby(y.gene.to_numpy()).mean()
    results=[]
    g=s.drop_duplicates('gene').set_index('gene').cc
    def include(u,tag,group):
        a=u.assign(cc=g.loc[u.index]).rename_axis('gene').reset_index()
        results.extend(resample(a,tag,group))
    q=z[z.match=='unrestricted']
    scores={k:matrix(y,np.arange(4)) for k,y in q.groupby('selection')}
    pri=scores['ac20']
    include(pri,'all','ac20')
    for name in ['ac10','ac14','RNA','c_adult_ac']:
        a=pri.index.intersection(scores[name].index)
        include(pri.loc[a]-scores[name].loc[a],'all','ac20_minus_'+name)
    for (key,b),pairs in z[(z.match!='unrestricted')&z.selection.eq('ac20')].groupby(['match','screen']):
        held=np.array([2-b,4-b])
        ori=matrix(q[q.selection.eq('ac20')],held)
        match=matrix(pairs,held)
        ids=match.index
        tag=key+'_screen'+str(b)
        include(ori,tag,'full')
        include(ori.loc[ids],tag,'same_genes')
        include(match,tag,'matched')
        include(ori.loc[ids]-match,tag,'change')
    df=pd.DataFrame(results,columns=['screen','group','genes','feature','estimate','lo','hi','positive','negative'])
    save(df,'local_checks.tsv')
    print(df[df.feature.isin(['T','ac20'])].pivot(index=['screen','group','genes'],columns='feature',values='estimate').round(4).to_string())
    # Confirm independent reassignment of held versus screening batch in the original summaries.
    ref=read(TARGET/'local_effects.tsv')
    for key,b in [('close',1),('close',2),('tight',1),('tight',2)]:
        a=df[(df.screen==key+'_screen'+str(b))&(df.group=='matched')].set_index('feature')
        t=ref[(ref.match==key)&(ref.scope=='all')&(ref.selection=='ac20')&(ref.screen==b)&(ref.side=='difference')].set_index('feature')
        for k in CHEM+['ac20','d_adult_ub','d_adult_ac']:
            np.testing.assert_allclose(a.loc[k,['estimate','lo','hi']].astype(float),t.loc[k,['estimate','lo','hi']].astype(float),atol=1e-7)


def ties():
    rows=[]
    x,y=contact_panel('grid')
    for variant in ['ice_area','ice_one','raw_area','raw_one']:
        a=preferences(x,variant).mean(2)
        for j,stage in enumerate(['P13','adult']):
            v=vote(a[:,j])
            for h,group in enumerate(['same','other']):
                sign=1-2*h
                normal=v*sign>.2
                alt=a[:,j,h]>1.5*a[:,j,1-h]
                strict=v*sign>.2000001
                rows.append([variant,stage,group,normal.sum(),alt.sum(),strict.sum(),sum(normal!=alt),sum(normal!=strict)])
                if variant!='raw_one':
                    assert np.array_equal(normal,alt) and np.array_equal(alt,strict)
    z=pd.DataFrame(rows,columns=['variant','age','side','primary','division','margin','disagree','ambiguous'])
    save(z,'thresholds.tsv')
    print(z.to_string(index=False))
    tab=[]
    for j,stage in enumerate(['P13','adult']):
        val=vote(a[:,j])
        for sign,group in [(1,'same'),(-1,'other')]:
            for cut in [.2,.2000001]:
                obs=sign*val>cut
                cc=x.cc.to_numpy()[obs]
                wt=weights(x.focal.to_numpy()[obs])
                for key in ['T','F']:
                    u=y[key][obs]
                    r=np.mean([estimate(np.column_stack([u[:,0,k],u[:,1:,1-k]]),cc,wt) for k in (0,1)],axis=0)
                    tab.append([stage,group,cut,key,int(obs.sum()),*interval(r[:,2])])
    save(pd.DataFrame(tab,columns=['age','group','threshold','key','n','estimate','lo','hi']),'tie_sensitivity.tsv')


if __name__=='__main__':
    direct()
    ties()
