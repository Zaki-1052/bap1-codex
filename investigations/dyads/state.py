# investigations/dyads/state.py
"""Test simple odds models for modification with bilinear contrasts of disjoint measurements."""
from odds import *

RELATIONS={'M_U':(1,0),'H_U':(2,0),'H_M':(2,1),'S_U':(3,0)}
UNITS=['U','M','H','S']


def state_products(mean,H):
    """Matrix of common-position products, [measurement 0, measurement 1] in squared percentage points."""
    vector=np.array([[-1,-1],[1,0],[0,1],[1,1]],float)
    base=np.array([100,0,0,0],float)
    m=mean.reshape(-1,16,2)@vector.T
    raw=H.reshape(-1,16,2,16,2).transpose(0,1,3,2,4)
    out=vector@raw@vector.T+m[:,:,None,:,None]*base[None,None,None,None,:]
    out+=m[:,None,:,None,:]*base[None,None,None,:,None]+np.outer(base,base)
    assert np.isfinite(out).all()
    # Both margins recover the observed group means. The complementary state includes untyped modified calls.
    assert np.max(np.abs(out[:,:,:,:,:3].sum(axis=-1)/100-(m+base)[:,:,None,:]))<1.e-6
    return out


def logodds(prod):
    """For i/j in test relative to control use E(test_i control_j) / E(test_j control_i)."""
    p=np.array([a for a,b in RELATIONS.values()])
    q=np.array([b for a,b in RELATIONS.values()])
    num=prod[...,q,p];den=prod[...,p,q]
    assert num.min()>0 and den.min()>0
    ratio=num/den
    o=np.log2(ratio)
    values=dict(zip(RELATIONS,np.moveaxis(o,-1,0)))
    values['cycle']=values['H_U']-values['M_U']-values['H_M']
    return values


def mean_product(raw,control,test):
    assert not set(control).intersection(test)
    a=np.array(control)
    b=np.array(test)
    return raw[:,a[:,None],b[None,:]].mean(axis=(1,2))


def observed(G):
    y=(G[...,:3,:].sum(axis=-2)-G[...,:,:3].sum(axis=-1))/100
    assert np.max(abs(y[...,:3].sum(axis=-1)))<1.e-7
    return dict(zip(UNITS,np.moveaxis(y,-1,0)))


def transfer(G,ratios,model):
    """Apply a flank contrast to symmetric core exposures. This uses core outcomes, without their direction."""
    a=ratios.copy()
    if model=='three_states':a['H_M']=a['H_U']-a['M_U']
    def signed(which):
        m,n=RELATIONS[which]
        x=np.exp2(a[which])
        exposure=(G[...,m,n]+G[...,n,m])/100
        return (x-1)/(x+1)*exposure
    hu=signed('H_U')
    mu=signed('M_U')
    hm=signed('H_M')
    s=signed('S_U')
    if model=='separate':
        d={'S':s,'from_H_M':hm}
    else:
        d={'M':mu-hm,'H':hu+hm,'S':mu+hu,'from_H_U':hu,'from_M_U':mu,'from_H_M':hm}
    return d


def all_ratios(panel,core,flank,stage):
    a,b=ARMS[stage]
    r={}
    records=[]
    for position,F in [('core',core),('flank',flank)]:
        P=mean_product(F,a,b)
        r[position]=logodds(P)
        measured=observed(P)
        reconstructed=transfer(P,r[position],'unrestricted')
        for k in ['M','H','S']:
            np.testing.assert_allclose(measured[k],reconstructed[k],atol=1.e-8)
        records.append(dict(panel=panel,stage=stage,position=position,**estimate(r[position]),
                            **estimate({k:measured[k] for k in ['M','H','S']}),
                            **estimate({k:x for k,x in reconstructed.items() if k.startswith('from')})))
    diff={k:r['core'][k]-r['flank'][k] for k in r['core']}
    records.append(dict(panel=panel,stage=stage,position='gap',**estimate(diff)))
    return records


def main():
    meta,z=load('fractions')
    positions={}
    for hdr,m,book in groups(meta,z):
        if hdr['series']!='all' or hdr['window']=='body':continue
        name=hdr['panel']
        positions.setdefault(name,{})[hdr['window']]=state_products(m,book['site'])
    ratios=[];models=[];pairs=[]
    for name,p in positions.items():
        core,flank=p['core'],p['flank']
        for stage in ARMS:
            ratios.extend(all_ratios(name,core,flank,stage))
        for i,j in zip(range(8,12),range(12,16)):
            row=dict(panel=name,first=BIO.sample_id.iloc[i],second=BIO.sample_id.iloc[j])
            f=logodds(flank[0,i,j]);c=logodds(core[0,i,j])
            for u in f:
                row.update({u+'_flank':f[u],u+'_core':c[u],u+'_gap':c[u]-f[u]})
            pairs.append(row)
        for train in [0,1]:
            F=mean_product(flank,[8+train,10+train],[12+train,14+train])
            C0=mean_product(core,[9-train,11-train],[13-train,15-train])
            r=logodds(F)
            y=observed(C0)
            for model in ['unrestricted','three_states','separate']:
                implied=transfer(C0,r,model)
                row=dict(panel=name,train=train+1,test=2-train,model=model)
                residual={'err_'+k:y[k]-implied[k] for k in ['M','H','S'] if k in implied}
                row.update(estimate(implied))
                row.update(estimate(residual))
                for k in ['M','H','S']:row['observed_'+k]=y[k][0]
                models.append(row)
    d=pd.DataFrame(ratios)
    e=pd.DataFrame(models)
    a=pd.DataFrame(pairs)
    old=read(TAB/'odds.tsv').rename(columns={'window':'position','contrast':'stage'})
    q=d.merge(old,on=['panel','position','stage'],validate='one_to_one')
    assert len(q)==len(positions)*8
    np.testing.assert_allclose(q.H_M,q.logOR,atol=1.e-8)
    for label,w in [('state_ratios',d),('state_transfer',e),('state_pairs',a)]:
        write(w,TAB/(label+'.tsv'),float_format='%.11g')
    selected=['atac_loss','atac_gain','ub_gain','ac_loss','frank_Late','frank_Early','ring_gain']
    print(d.loc[d.panel.isin(selected)&d.stage.eq('adult'),['panel','position','M_U','H_U','H_M','S_U','cycle','M','H','S',
            'from_H_U','from_H_M']].round(3).to_string(index=False))
    print(e.loc[e.panel.isin(selected)&e.model.eq('three_states'),['panel','train','M','H','S','observed_M','observed_H','observed_S',
                               'err_H','err_S']].round(3).to_string(index=False))


if __name__=='__main__':main()
