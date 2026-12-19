# investigations/direction/atlas_bounds.py
"""How far would weights on observed adult reference classes have to move?

All profile locations and fitted slope units are kept explicit. This
does not estimate actual cell proportions in a lab preparation.
"""
from common import *
from scipy.optimize import linprog
from scipy.stats import t as student

TAB=Path(__file__).resolve().parent/'results'
SETS=['gain','loss','gain_both','gain_neither','gain_ac_loss','loss_ac_loss']
DEEP=['Granule','Golgi','MLI','MLI_Cdh22','Purkinje','Oligo','Bergmann']
TARGET=['gain_A',*[k+'_T' for k in SETS]]
PANEL=['local','cal7','cal79','overlap','all7']
RISKS={'strand':['gain_A'],'strand_and_gain':['gain_A','gain_T'],'age_groups':['gain_A','gain_T','loss_T'],
       'levels':['gain_T','loss_T'],'all_levels':TARGET[1:],'all':TARGET}
LIMITS={'points':(0.,0.),'relaxed':(.5,1.),'very_relaxed':(1.,2.)}


def assemble(df,subset):
    """Assemble a matrix of paired changes relative to granule in each cell type."""
    main=df[df.population==subset].copy()
    names=sorted(main[main.support=='per_class'].category.unique())
    assert len(names)==12
    frame=main.set_index(['support','category','group','outcome','measurement'])[list(range(20))].sort_index()
    assert frame.index.is_unique
    def profile(method,group,name,feature):
        def get(s,c,y):
            return frame.loc[(s,c,group,y,feature),:].to_numpy(float)
        if method=='all7':
            return get('common','seven',name)
        if method=='overlap':
            if name=='Granule':return np.zeros(20)
            return get('paired',name,name)-get('paired',name,'Granule')
        v=get('per_class',name,name)
        if method!='local':
            age='age'+method[3:]
            v=v+get('external','all',age)-get('per_class',name,age)
        return v
    def dna(group):
        def get(name):
            return frame.loc['external','all',group,name,'mean_T'].to_numpy(float)
        return np.stack([get('mut_'+s)-get('ctrl_'+s) for s in ['F','M']])
    targets={}
    for group in SETS:
        if subset!='both' and group not in ['gain','loss']:continue
        targets[group+'_T']=dna(group)
    for method in PANEL:
        if method=='all7' and subset!='both':continue
        labels=names if method!='all7' else DEEP
        out={}
        for key in TARGET:
            group,measure=key.rsplit('_',1)
            term='mean_T' if measure=='T' else 'A'
            if (method in ['overlap','all7'] or subset!='both') and group not in ['gain','loss']:continue
            try:
                v=np.stack([profile(method,group,name,term) for name in labels])
            except KeyError as err:
                print('insufficient common support',method,key,str(err),flush=True)
                continue
            assert v.shape==(len(labels),20) and np.isfinite(v).all()
            out[key]=v
        yield method,labels,out,targets


def fit(X,y,width,only):
    """Minimize total positive mass for differences of two simplex weights.

    No upper cap initially. A solution with required TV distance >1 rules out
    a feasible pair of mixtures as surely as an unsupported direction.
    """
    n=X.shape[1]
    v=np.r_[np.ones(n),np.zeros(n)]
    w=np.column_stack([X,-X])
    bounds=[(0.,None)]*(n*2)
    if only is not None:
        for i in range(n):
            if i!=only:bounds[n+i]=(0.,0.)
        bounds[only]=(0.,0.)
    constraints=np.r_[np.ones(n),-np.ones(n)][None,:]
    result=linprog(v,A_ub=np.vstack([w,-w]),b_ub=np.r_[y+width,-y+width],
                   A_eq=constraints,b_eq=np.zeros(1),bounds=bounds,method='highs')
    if result.status==2:return np.nan,None
    if not result.success:raise RuntimeError(result.message)
    delta=result.x[:n]-result.x[n:]
    tv=np.abs(delta).sum()/2
    np.testing.assert_allclose(tv,result.fun,atol=1.e-7)
    assert (abs(X@delta-y)<=width+1.e-6).all() and abs(delta.sum())<=1.e-7
    if only is not None:np.testing.assert_allclose(delta[only],-tv,atol=1.e-7)
    return tv,delta


def outputs(src,basis):
    details=[];tv=[];solution=[];profile=[];control=[]
    for tag in ['both','0','1']:
        for version,names,q,t in assemble(src,tag):
            meta=dict(population=tag,method=version)
            for key,v in q.items():
                g=names.index('Granule')
                r=v-v[g]
                for j,label in enumerate(names):
                    vals=r[j]
                    width=student.ppf(.975,18)*np.sqrt(18/19*((vals[1:]-vals[1:].mean())**2).sum())
                    profile.append(dict(**meta,feature=key,cell=label,level=v[j,0] if version!='overlap' else np.nan,
                        minus_granule=vals[0],chr_low=vals[0]-width,chr_high=vals[0]+width))
                top=np.max(v,axis=0);low=np.min(v,axis=0)
                details.append(dict(**meta,feature=key,min_class=names[v[:,0].argmin()],max_class=names[v[:,0].argmax()],
                         high=top[0],low=low[0],span=top[0]-low[0],min_omit_span=(top-low)[1:].min(),
                         max_omit_span=(top-low)[1:].max(),max_granule_reduction=v[g,0]-low[0]))
            if tag!='both':continue
            # For all7 on common support, use the tested T at exactly those
            # coordinates. For overlap only relative differences are known for
            # individual pairs, so the joint optimization is exploratory.
            if version=='all7':
                for group in ['gain','loss']:
                    lookup=src[(src.support=='common')&src.group.eq(group)&src.measurement.eq('mean_T')].set_index('outcome')
                    def take(k):
                        return lookup.loc[k,list(range(20))].to_numpy(float)
                    if group+'_T' in q:
                        assert 'mut_F' in lookup.index
                        t={**t,group+'_T':np.stack([take('mut_'+s)-take('ctrl_'+s) for s in ['F','M']])}
            for key,z in t.items():
                if key in q:control.append(dict(method=version,feature=key,all=z.mean(0)[0],female=z[0,0],male=z[1,0]))
            for population,delta in basis.items():
                if population!='paired_normal' and version not in ['local','cal7']:continue
                for restriction,labels in RISKS.items():
                    if not all(k in q for k in labels):continue
                    if population!='paired_normal' and 'gain_A' not in labels:continue
                    X=np.stack([q[k][:,0] for k in labels])
                    y=np.array([delta if k=='gain_A' else t[k].mean(0)[0] for k in labels])
                    for err,(s1,s2) in LIMITS.items():
                        width=np.array([s1 if key=='gain_A' else s2 for key in labels])
                        for direction,only in [('any',None),('granule_loss',names.index('Granule'))]:
                            value,d=fit(X,y,width,only)
                            label=dict(**meta,pilot=population,test=restriction,source=direction,tolerance=err)
                            tv.append(dict(**label,strand_value=delta,minimum=value,can_fit=bool(value<=1+1e-7)))
                            if d is not None:
                                solution.extend(dict(**label,cell=n,net_change=w) for n,w in zip(names,d))
                                if restriction=='strand':
                                    reach=np.ptp(X) if only is None else X[0,only]-X.min()
                                    np.testing.assert_allclose(value,max(0.,-delta-s1)/reach,atol=1.e-7)
    for name,tab in [('profiles',profile),('limits',details),('inputs',control),('bounds',tv),('solutions',solution)]:
        write(pd.DataFrame(tab),TAB/f'mixture_{name}.tsv.gz',float_format='%.10g')
    z=pd.DataFrame(tv)
    print(z.query("pilot=='paired_normal' and source=='any'").pivot(index=['method','test'],columns='tolerance',values='minimum').round(3).to_string())
    print(pd.DataFrame(details).query("population=='both' and method=='local'").round(3).to_string(index=False))


def main():
    # Simple algebraic and infeasibility tests for the bounded optimization.
    x=np.array([[5.,2.,0.],[99.,79.,49.]])
    tv,d=fit(x,np.array([-1.,-10.]),np.zeros(2),0)
    np.testing.assert_allclose(tv,.2,atol=1.e-8)
    test,_=fit(x,np.array([-1.,10.]),np.zeros(2),0)
    assert np.isnan(test)
    print('Verification under known weights and an impossible direction passed.',flush=True)
    overall=read(TAB/'atlas_profiles.tsv.gz',dtype={'population':str,'split':str})
    src=overall[overall.outcome.notna()].copy()
    data=[]
    for field in ['mean_T','A']:
        z=src.dropna(subset=[field])
        q=z.pivot(index=['population','support','category','group','outcome','split'],columns='omit',values=field)
        p=q.groupby(level=list(range(5))).mean()
        p=p.loc[q.groupby(level=list(range(5))).size().eq(4)]
        assert np.isfinite(p).all().all()
        frame=p.reset_index()
        frame.insert(5,'measurement',field)
        data.append(frame)
    source=pd.concat(data,ignore_index=True)
    obs=read(TAB/'pilot_effects.tsv.gz')
    b=obs[(obs.group=='gain')&obs.metric.eq('A')&obs.response.eq('pilot')&
          obs.comparison.eq('all')&obs.result.eq('mutant_minus_control')]
    keys=['paired_normal','both_strands','single_adjusted']
    values=b.set_index('mode').loc[keys,'value'].to_dict()
    outputs(source,values)


if __name__=='__main__':main()
