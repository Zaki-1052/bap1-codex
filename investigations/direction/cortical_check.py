# investigations/direction/cortical_check.py
"""Reconstruct the four-split main contrasts and recover individual samples."""
from cortical import *


def contrasts():
    tab=read(TAB/'cortical_design.tsv.gz')
    x=read(TAB/'cortical_effects.tsv.gz')
    with np.load(TAB/'cortical_gram.npz') as h:gram=h['gram']
    controls={}
    sel=tab[tab.rule=='paired1']
    for (tissue,label,screen),loc in sel.groupby(['tissue','group','split']):
        assert loc.chrom.tolist()==AUTO
        arr=gram[loc['index'].values]
        out=[]
        for c in ['none',*AUTO]:
            m=arr[loc.chrom!=c].sum(0)
            fit=np.linalg.solve(m[:7,:7],m[:7,7:])[1]
            early,late=fit[1]-fit[0],fit[3]-fit[2]
            out.append([*fit,early,late,fit[2]-fit[0],fit[3]-fit[1],late-early])
        controls.setdefault((tissue,label),[]).append(out)
    mean={tag:np.mean(val,axis=0) for tag,val in controls.items()}
    for (tissue,label),a in mean.items():
        reference=x.query("tissue==@tissue and group==@label and rule=='paired1' and metric=='A' and mode=='fit'").set_index('contrast')
        np.testing.assert_allclose(a[0],reference.loc[LABELS,'value'],atol=1.e-8)
    print('Main A fits reconstructed over both tissues, all classes and effects.')
    sums=[]
    for key1,key2 in [(('cortex','gain'),('cerebellum','gain'))]+[((d,'gain'),(d,k)) for d in ['cerebellum','cortex'] for k in ['stable','loss']]:
        d=mean[key1]-mean[key2]
        h=t.ppf(.975,18)*np.sqrt(18)*np.std(d[1:],axis=0)
        for j,label in enumerate(LABELS):
            sums.append(dict(first='_'.join(key1),second='_'.join(key2),contrast=label,value=d[0,j],
                           lo=d[0,j]-h[j],hi=d[0,j]+h[j]))
    q=pd.DataFrame(sums)
    write(q,TAB/'cortical_contrasts.tsv')
    print(q.query("contrast=='interaction' or contrast=='late_effect'").round(3).to_string(index=False),flush=True)


def panel():
    ids=inputs()
    frames=pop.regions()
    target=read(TAB/'cortical_design.tsv.gz').query("rule=='paired1' and group=='gain'")
    science=read(TAB/'cortical_splits.tsv.gz').query("rule=='paired1' and group=='gain' and mode=='fit' and metric=='A'")
    cov=defaultdict(list)
    for chrom in AUTO:
        x,m,pos,sub,g,code,shift,_=pop.prepare(chrom,frames)
        z=observations(chrom,sub)
        total=z.sum(2)
        n=total[...,1]
        good=(n[:,:2]>=5).all(1)&(n[:,4:10]>=2).all(1)
        use=good&(z[:,:,:,1].min((1,2))>0)&x.wide.values[g]
        # Direct aggregation in pandas. Use label order instead of indexing
        # the earlier matrix of screening means.
        controls=[0,1,*range(4,10)]
        data=100*total[good][:,controls,0]/total[good][:,controls,1]
        frame=pd.DataFrame(data,columns=[pub.LI[j] for j in controls]).groupby(g[good])
        levels=frame.mean().reindex(range(len(x)))
        covered=frame.size().reindex(range(len(x)),fill_value=0).to_numpy()>=5
        for split in ['11','22']:
            a,b=map(int,split)
            select=pub.LI[4:10][a-1::2]
            age=levels[pub.LI[b-1]]-levels[select].mean(1)
            for source,flag in [('cortex',age.values>=20),('cerebellum',m['gain',split])]:
                ii=np.flatnonzero(use&(covered&flag)[g])
                expect=target[(target.tissue==source)&(target.split==int(split))&(target.chrom==chrom)]
                assert len(ii)==expect.sites.item()
                c=z[ii,:,:,0].astype(float)/z[ii,:,:,1]
                X,_=orient(code[ii],shift[ii])
                y=np.column_stack([X,100*(c[:,:,0]-c[:,:,1]),100*c.mean(2)])
                cov[split,source].append(y.T@y)
        print('Pandas support checked',chrom,flush=True)
    summaries=[]
    for (split,source),rows in cov.items():
        a,b=map(int,split)
        mm=np.sum(rows,axis=0)
        slope=np.linalg.lstsq(mm[:7,:7],mm[:7,7:19],rcond=None)[0][1]
        raw=mm[0,19:]/mm[0,0]
        early=[j for j in range(4,10) if j not in list(range(4,10))[a-1::2]]
        late=[1 if b==1 else 0]
        for label,js in zip(LABELS[:4],[early,[10,11],late,[2,3]]):
            check=science[(science.tissue==source)&(science.split==int(split))&(science.contrast==label)]
            np.testing.assert_allclose(slope[js].mean(),check.value.item(),atol=1.e-7)
            for j in js:
                summaries.append(dict(split=split,tissue=source,stage=label,library=pub.LI[j],
                         sites=int(mm[0,0]),mean_T=raw[j],slope=slope[j]))
    s=pd.DataFrame(summaries)
    write(s,TAB/'cortical_libraries.tsv')
    print(s.round(4).to_string(index=False))


if __name__=='__main__':
    contrasts()
    panel()
