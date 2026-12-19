# reviews/em_alternatives/controls.py
"""Internal controls for EM recovery using disjoint adult evoC high-mC genomic sites."""
from study import np, pd, OUT, write, read, Study, Table, strata
from common import R,hash_file
from join import reference
from plasmid import REF,circular
from paired import pref

OUTCOMES=['gap_C','gap_M','change','mean_C','mean_M','depth_shift','evo_M_C','evo_M_M','evo_H_C','evo_H_M','A','TET']


def evoc(s):
    t=reference('P39')
    np.testing.assert_array_equal(t['pos'],s.pos)
    np.testing.assert_array_equal(t['chrom'],s.chrom)
    metadata=read(R/'investigations/acquisition/results/libraries.tsv')
    xref=read(R/'investigations/em_strands/results/export.tsv')
    assert metadata.offset.tolist()==list(range(16))
    rows=metadata.set_index('sample_id').loc[xref.drop_duplicates('sample').evoC]
    assert rows.stage.eq('adult').all()
    assert rows.sex.tolist()==['male','male','female','female']*2
    assert rows.batch.tolist()==[1,2,1,2]*2
    assert rows.condition.tolist()==['control']*4+['mutant']*4
    assert rows.offset.tolist()==[10,11,8,9,14,15,12,13]
    x=t['evo'][:,rows.offset.to_numpy(),:]
    assert x.shape==(len(s.a),8,4)
    n=x[:,:,2:].sum(2)
    assert n.min()>0 and np.min(x[:,:,2]-x[:,:,0]-x[:,:,1])>=0
    return n,x[:,:,:3]


def comparisons(s,j,opp,screen,n,x):
    # Sum the two independent screen libraries within a genotype, including
    # both sexes. The observed EM pair is from the other cohort.
    k=1-j%2
    assert 3-int(screen[1])==j%2+1 and k not in [j,opp]
    alt=np.array([[k,k+2],[k+4,k+6]])
    counts=x[:,alt,:].sum(2)
    depth=n[:,alt].sum(2)
    me=counts[:,:,0]/depth
    total=counts[:,:,2]/depth
    stable=s.group(screen,'stable')
    yield 'stable',stable
    for pct in [70,80,90]:
        yield f'high_M{pct}',stable&(depth.min(1)>=10)&(me.min(1)>=pct/100.)
    yield 'low_T10',stable&(depth.min(1)>=10)&(total.max(1)<=.1)


def matched(code,chrom,group,outcome,check):
    """Exact reference words with equal weight in each arm. Recompute weights after each omission."""
    unique,labels=np.unique(code,return_inverse=True)
    p=len(unique)
    block=labels+group*p+(chrom-1)*2*p
    raw=np.stack([np.bincount(block,weights=z,minlength=19*2*p)
                  for z in [np.ones(len(block)),*outcome.T]],axis=1).reshape(19,2,p,-1)
    total=raw.sum(0)
    data=np.concatenate([total[None],total[None]-raw],axis=0)
    n=data[:,:,:,0]
    mass=n.min(axis=1)
    w=np.divide(mass[:,None],n,out=np.zeros_like(n),where=n>0)
    assert mass.sum(1).min()>0
    estimates=np.einsum('ijk,ijkl->ijl',w,data[:,:,:,1:])/mass.sum(1)[:,None,None]
    np.testing.assert_allclose(estimates[:,0,-2:],estimates[:,1,-2:],atol=1.e-10)
    if check:
        frame=pd.DataFrame(outcome,columns=OUTCOMES)
        frame['arm']=group
        frame['word']=code
        for omit in [0,4,19]:
            f=frame[chrom!=omit]
            sizes=f.groupby(['word','arm']).size().unstack().dropna()
            means=f.groupby(['word','arm'])[OUTCOMES].mean().loc[sizes.index]
            for a in [0,1]:
                q=means.xs(a,level=1)
                np.testing.assert_allclose(np.average(q.values,axis=0,weights=sizes.min(1)),estimates[omit,a],atol=1.e-8)
        print('Matched complete and chr4/19 estimates independently grouped and checked.')
    count=total[:,:,0]
    wt=w[0]
    meta=dict(words=int((mass[0]>0).sum()),mass=int(mass[0].sum()))
    for j,k in enumerate(['gain','reference']):
        meta[k+'_eligible']=int(count[j].sum())
        meta[k+'_matched']=int(count[j,wt[j]>0].sum())
        meta[k+'_effective']=mass[0].sum()**2/(wt[j]**2@count[j])
    return estimates,meta


def plasmid(s):
    a=read(R/'investigations/em_strands/results/plasmid_data.tsv.gz')
    a=a[a['pad']==10]
    positions=np.sort(a.base0.unique())
    assert len(positions)==163
    seq=REF.read_text().split('>plasmid_puc19c')[-1].replace('\n','').strip().upper()
    assert len(seq)==2686
    words,comp,profiles,risk=pref.load()
    keys={k:i for i,k in enumerate(words)}
    records=[]
    for j in positions:
        u=keys[circular(seq,j)]
        d=a[a.base0==j]
        assert len(d)==8
        np.testing.assert_allclose(d.A,profiles[-2,u,0]-profiles[-1,u,0],atol=1.e-8)
        records.append(dict(base0=j,word=words[u],code=u,reverse_code=comp[u],A=d.A.iloc[0],TM=d.TM.iloc[0]))
    p=pd.DataFrame(records)
    write(p,OUT/'plasmid_contexts.tsv',float_format='%.12g')
    print('pUC19',hash_file(REF),'strong-A',sum(abs(p.A)>=2),'A SD',p.A.std(ddof=0))
    c=s.frame.code.to_numpy()
    info=[]
    for label in ['11','12','21','22']:
        use=s.group(label,'gain')&(s.nmin>=3)
        strong=use&(abs(s.a)>=2)
        for name,mask in [('all',use),('strong_A',strong)]:
            info.append(dict(screen=label,group=name,eligible=mask.sum(),sd=s.a[mask].std(),
                 exact=np.isin(c[mask],p.code).sum(),either_orientation=np.isin(c[mask],np.r_[p.code,p.reverse_code]).sum()))
    write(pd.DataFrame(info),OUT/'plasmid_overlap.tsv')


def main():
    s=Study()
    n,x=evoc(s)
    plasmid(s)
    tab=Table('controls',['population','reference','arm'])
    code=s.frame.code.to_numpy()
    sign=np.sign(s.a)
    classes={'strong_A':abs(s.a)>=2,
             'aligned':(abs(s.a)>=1)&(sign*s.tm>=.5),
             'opposed':(abs(s.a)>=1)&(sign*s.tm<=-.5)}
    for pair,j,opp,screen in strata():
        gain=s.group(screen,'gain')
        for label,control in comparisons(s,j,opp,screen,n,x):
            assert not (gain&control).any()
            for key,mask in classes.items():
                if key!='strong_A' and label not in ['stable','high_M80']:continue
                use=mask&(s.nmin>=3)&(gain|control)
                k=np.flatnonzero(use)
                z=s.p[k][:,[j,j+4]]*100
                gap=sign[k,None]*(z[:,:,0]-z[:,:,1])
                w=s.n[k][:,[j,j+4]]
                ratio=np.log2(w[:,:,0]/w[:,:,1])*sign[k,None]
                count=x[k][:,[j,j+4]]
                rates=100*count/n[k][:,[j,j+4],None]
                outcome=np.column_stack([gap,gap[:,1]-gap[:,0],z.mean(2),ratio[:,1]-ratio[:,0],
                                         rates[:,:,0],rates[:,:,1],abs(s.a[k]),s.tm[k]*sign[k]])
                assert np.isfinite(outcome).all() and outcome.shape[1]==len(OUTCOMES)
                est,meta=matched(code[k],s.chrom[k],control[k].astype(int),outcome,
                                 key=='strong_A' and label=='high_M80' and pair=='M1' and screen=='12')
                for arm,val in zip(['gain','reference','difference'],[est[:,0],est[:,1],est[:,0]-est[:,1]],strict=True):
                    tab.add((key,label,arm),pair,screen,dict(zip(OUTCOMES,val.T)),**meta)
        print('Matched',pair,screen)
    out=tab.finish()
    print(out.query("metric=='change'").round(3).to_string(index=False))
    print(out.query("population=='strong_A'").pivot(index=['reference','arm'],columns='metric',values='value').round(3).to_string())


if __name__=='__main__':main()
