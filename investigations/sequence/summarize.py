# investigations/sequence/summarize.py
"""Contrasts of within-window slopes, retaining paired measurements and genomic dependence."""
from collections import defaultdict
from scipy.stats import t as student
from populations import EVENTS,tiles,FOLDS,age_indices
from common import *
from sources import TAB,KEEP
from slopes import PN,LABELS,fit,MODELS

KEYS=['source','version','spec','group']
JK=student.ppf(.975,18)
BIO=student.ppf(.975,3)
ORDER=['11','12','21','22']
LAB=['P12_ctrl','P12_mut','adult_ctrl','adult_mut','P12','adult','normal','mut_age','interaction']
PAIR=['F1','F2','M1','M2']


def sets(stage,prefix=None):
    root=KEEP/stage
    stats=read(TAB/(stage+'_files.tsv'))
    assert list(stats.chrom)==AUTO
    data=defaultdict(dict)
    index=[]
    for j,file in enumerate(stats.itertuples()):
        f=root/f'{file.chrom}.npz'
        assert hash_file(f)==file.sha256 and hash_file(f.with_suffix('.parquet'))==file.index_sha256
        t=pd.read_parquet(f.with_suffix('.parquet'),use_threads=False)
        assert len(t)==file.n and t.chrom.eq(file.chrom).all()
        index.append(t)
        with np.load(f) as z:
            arrays={k:z[k] for k in z.files}
        for row in t.itertuples():
            key=tuple(getattr(row,k) for k in KEYS)
            if prefix and key[0]!=prefix:continue
            m=arrays[row.source][row.index]
            if row.split not in data[key]:
                data[key][row.split]=[np.zeros((19,*m.shape)),np.zeros((19,3),'i8')]
            matrices,sizes=data[key][row.split]
            assert sizes[j,0]==0 and m[PN,PN]>0
            matrices[j]=m
            sizes[j]=[row.tiles,row.dyads,row.cells]
    return data,pd.concat(index,ignore_index=True)


def assemble(info):
    """Produce split x jackknife x predictor x outcome arrays."""
    keys=sorted(info)
    z=[];s=[]
    for k in keys:
        a,b=info[k]
        total=a.sum(0,keepdims=True)
        z.append(np.concatenate([total,total-a],axis=0))
        s.append(b.sum(0))
    h=np.stack(s)
    return np.stack(z),dict(zip(['tiles_min','dyads_min','cells_min'],h.min(0)))|dict(zip(
                            ['tiles_max','dyads_max','cells_max'],h.max(0)))


def coefficients(arr,version,reduced=False):
    allow=('extra_cg',) if version=='no_extra' else ()
    use=list(MODELS) if not reduced else ['common','joint','formation','titration']
    terms=[];stats=[]
    for label,key,b in fit(arr,which=use,allow_constant=allow):
        terms.append((label,key));stats.append(b)
    return terms,np.stack(stats,axis=-2)


def ranges(v):
    # Input split x 20 x ... with full and 19 leave-one-chromosome-out estimates.
    x=v.mean(0)
    assert x.shape[0]==20
    y=x[1:]
    r=JK*np.sqrt(18/19*((y-y.mean(0))**2).sum(0))
    return dict(value=x[0],lo=x[0]-r,hi=x[0]+r,split_low=v[:,0].min(0),split_high=v[:,0].max(0))


def tidy(prefix,terms,contrasts,out,pairs=None):
    assert out.shape[1:]==(20,len(terms),len(contrasts))
    values=ranges(out)
    if pairs is not None:
        assert pairs.shape==(4,len(terms),len(contrasts))
        np.testing.assert_allclose(values['value'],pairs.mean(0),atol=1e-8)
        w=BIO*pairs.std(axis=0,ddof=1)/2
        values.update(pool_lo=values['value']-w,pool_hi=values['value']+w)
        values.update(dict(zip(PAIR,pairs)))
    m=pd.MultiIndex.from_tuples([(a,b,k,o) for a,b in terms for k,o in contrasts],
                               names=['model','feature','effect','outcome'])
    d=pd.DataFrame({k:t.ravel() for k,t in values.items()},index=m)
    return d.reset_index().assign(**prefix)


def lab_means(b,keys):
    a=b.reshape(*b.shape[:-1],16,len(EVENTS))
    if keys==['00']:
        states=a.reshape(*a.shape[:3],4,4,len(EVENTS))
        paired=states[0,0].transpose(2,0,1,3)
        pools=states.mean(axis=-2)
    else:
        assert keys==ORDER
        # Held sets have one female and male of the same suffix/batch per stage.
        # Selection on the other suffix/batch varies over the four screens.
        obs=np.stack([np.take(a[i],age_indices(*map(int,k))[1],axis=-2) for i,k in enumerate(keys)])
        assert obs.shape==(4,20,a.shape[2],4,2,len(EVENTS))
        pools=obs.mean(-2)
        # Average estimates from each actual biological measurement, not from
        # multiple selections of each measurement as if these were new samples.
        by=np.zeros((4,a.shape[2],4,len(EVENTS)))
        freq=np.zeros((4,4))
        for v,k in enumerate(keys):
            ids=age_indices(*map(int,k))[1]
            for stage in range(4):
                for j in range(2):
                    ix=ids[stage,j]%4
                    by[ix,:,stage]+=obs[v,0,:,stage,j]
                    freq[ix,stage]+=1
        assert (freq==2).all()
        paired=by/2.
    def combine(q):
        u,v,x,y=np.moveaxis(q,-2,0)
        assert np.max(np.abs(q[...,0]-q[...,1]-q[...,2]-q[...,3]))<1e-6
        return np.stack([u,v,x,y,v-u,y-x,x-u,y-v,(y-x)-(v-u)],axis=-2)
    return combine(pools),combine(paired)


def lab_report(prefix,terms,slopes,keys):
    out,pair=lab_means(slopes,keys)
    effects=[(k,q) for k in LAB for q in EVENTS]
    table=tidy(prefix,terms,effects,out.reshape(*out.shape[:-2],-1),pair.reshape(*pair.shape[:-2],-1))
    pace=None
    if prefix['group'].startswith(('gain','loss')):
        # If all within-window contrasts attenuate as if moving a smaller fraction
        # through one linear path in the same duration, the slopes should scale too.
        assert terms[0]==('level','mean')
        u=out[:,:,:,6,:]
        v=out[:,:,:,7,:]
        normal=u[:,:,0,0]
        if np.min(np.abs(normal))>=8:
            rate=v[:,:,0,0]/normal
            residual=v-rate[:,:,None,None]*u
            assert np.max(np.abs(residual[:,:,0,0]))<1e-9
            items=[('residual',k) for k in EVENTS]
            pace=tidy(prefix,terms,items,residual)
            rate_stats=ranges(rate)
            for field,val in rate_stats.items():pace['pace_'+field]=val
    return table,pace


def public_report(prefix,terms,b):
    """Keep the effect comparison and individual source measurements."""
    outcomes={}
    src=prefix['source']
    def add(name,x,field='total'):
        assert (name,field) not in outcomes
        outcomes[name,field]=x
    def gu(g):
        assert g.shape[-1]==8
        a=g.reshape(*g.shape[:-1],4,2)
        ref=a[...,0,:].mean(-1)
        add('Gu_WT',ref)
        for j,marker in enumerate(['a1','a2','a1dN'],1):
            add('Gu_'+marker,a[...,j,:].mean(-1)-ref)
        add('Gu_a1_vs_a2',a[...,1,:].mean(-1)-a[...,2,:].mean(-1))
        add('Gu_dN_vs_a1',a[...,3,:].mean(-1)-a[...,1,:].mean(-1))
    def li(x):
        a=x[...,:2].mean(-1);b=x[...,2:4].mean(-1)
        add('Li_WT39',a);add('Li_KO39',b);add('Li39',b-a)
        if x.shape[-1]==12:
            c=x[...,4:10].mean(-1);d=x[...,10:12].mean(-1)
            add('Li_WT0',c);add('Li_KO0',d);add('Li0',d-c)
            add('Li_age',a-c);add('Li_difference',(b-a)-(d-c))
    if src=='gu':gu(b)
    elif src in ['li','li39']:li(b)
    elif src=='dnmt':gu(b[...,:8]);li(b[...,8:])
    elif src=='dnmt_held':
        add('Li_WT39_held',b[...,0]);add('Li_KO39_held',b[...,1])
        add('Li39_held',b[...,1]-b[...,0])
    elif src=='he':
        assert b.shape[-1]==16
        for j,tag in enumerate(['total','H','total_depth','H_depth']):
            v=b[...,8*(j//2)+j%2:8*(1+j//2):2]
            a=v[...,:2].mean(-1)
            c=v[...,2:].mean(-1)
            add('He7',a,tag);add('He79',c,tag);add('He_age',c-a,tag)
    elif src in ['pc4','pc6']:
        if src=='pc6':
            m=b[...,:6:2];s=b[...,1:6:2]
            add('PC_KO',b[...,6:8].mean(-1),'depth')
            add('PC_WT',b[...,8:12].mean(-1),'depth')
        else:
            m=b[...,::2];s=b[...,1::2]
        for tag,x in [('M',m),('total',s),('H',s-m)]:
            control=x[...,1:].mean(-1)
            add('PC_WT',control,tag);add('PC_KO',x[...,0],tag)
            add('PC_effect',x[...,0]-control,tag)
            if src=='pc6':
                add('PC_KO_WT1',x[...,0]-x[...,1],tag)
                add('PC_KO_WT2',x[...,0]-x[...,2],tag)
    else:raise ValueError(src)
    results=tidy(prefix,terms,list(outcomes),np.stack(list(outcomes.values()),axis=-1))
    raw=tidy(prefix,terms,[('obs',str(j)) for j in range(b.shape[-1])],b)
    return results,raw


def meta_corr(data):
    m=data['lab','primary','all','all']['00'][0].sum(axis=0)
    x=m[:PN,:PN]
    corr=x/np.sqrt(x.diagonal()[:,None]*x.diagonal()[None])
    df=pd.DataFrame(corr,columns=LABELS,index=LABELS)
    write(df.rename_axis('feature').reset_index(),TAB/'within_correlations.tsv')
    vifs=[]
    for method,cols in MODELS.items():
        z=df.loc[cols,cols].to_numpy()
        for term,val in zip(cols,np.diag(np.linalg.inv(z))):
            vifs.append(dict(model=method,feature=term,vif=val))
    write(pd.DataFrame(vifs),TAB/'variance_inflation.tsv')


def calc(stage):
    data,all_counts=sets(stage)
    write(all_counts,TAB/f'{stage}_support.tsv.gz')
    if stage=='lab':
        meta_corr(data)
        n=all_counts.query("group=='all'")
        assert n.tiles.sum()==1486012 and n.dyads.sum()==11838557
    effects=[];pace=[];failed=[];samples=[]
    for key,info in data.items():
        source,version,spec,group=key
        prefix=dict(zip(KEYS,key))
        mat,counts=assemble(info)
        prefix.update(counts)
        if sorted(info) not in [['00'],ORDER] or counts['cells_min']<200 or (mat[...,PN,PN]<40).any():
            failed.append(dict(**prefix,reason='fewer than 200 cells, missing split or fewer than 40 on deletion'))
            continue
        terms,slopes=coefficients(mat,version,reduced=stage=='sensitivity')
        if source=='lab':
            result,counter=lab_report(prefix,terms,slopes,sorted(info))
            if counter is not None:pace.append(counter)
        else:
            result,library=public_report(prefix,terms,slopes)
            samples.append(library)
        effects.append(result)
    out=pd.concat(effects,ignore_index=True)
    if pace:write(pd.concat(pace,ignore_index=True),TAB/f'{stage}_pace.tsv.gz',float_format='%.11g')
    if samples:write(pd.concat(samples,ignore_index=True),TAB/f'{stage}_observed.tsv.gz',float_format='%.11g')
    write(pd.DataFrame(failed,columns=[*KEYS,*counts.keys(),'reason']),TAB/f'{stage}_unsupported.tsv')
    write(out,TAB/f'{stage}_effects.tsv.gz',float_format='%.11g')
    print('valid',len(effects),'insufficient',len(failed),len(out),flush=True)
    sel=out.query("model in ['common','level'] and feature in ['mean','A','B','TM','D1'] and "
            "version=='primary' and group in ['all','gain','loss','P20_high','P20_low','gain_both','loss_ac_loss'] and "
            "outcome in ['H','total'] and effect in ['normal','P12','adult','interaction','adult_ctrl','PC_effect','Li0','Li39','Gu_a1','Gu_a2','Gu_a1dN','He7','He79']")
    if len(sel)>0:
        print(sel.pivot(index=['source','spec','group','effect','outcome'],columns='feature',values='value').round(4).to_string())


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('stage')
    calc(p.parse_args().stage)
