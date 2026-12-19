# investigations/masking/comparison.py
"""Reference sensitivity in matched collections on the same 500 bp age windows.

Use the same marker populations, DNA controls and sites. Report mean
changes per window, log ratios of the mean across regions, each sample
and contrasts of effects. Keep the two quantities deliberately separate.
"""
from contrasts import *
from collections import defaultdict
from scipy.stats import t
from itertools import product
from argparse import ArgumentParser

REG=R/'investigations/regulatory_dna/results'
WEIGHTS=REG/'upward_ub_weights.tsv.gz'
FIELDS=['before_cpm','after_cpm','log_ratio','mean_log','aggregate','increase','decrease','at_least_3','screen_gain','screen_loss']
LENGTHS_BP=[500,1000,3000]


def read_data(tag):
    table=read(RESULT/f'paired_counts_{tag}.tsv')
    groups=['lab'] if tag=='ub_6' else ['lab','full']
    condition=['P12','P94'] if tag=='normal' else ['control','mutant']
    assert set(table['index'])==set(groups)
    for index in groups:
        z=table[table['index']==index].sort_values(['condition','run']).reset_index(drop=True)
        assert set(z.number)==set(GROUPS[tag])
        assert z.condition.tolist()==np.repeat(condition,len(z)//2).tolist()
        hold=z.set_index('run')
        if index=='lab':ref=hold
        else:
            sources=['label','condition','raw','after','assay']
            pd.testing.assert_frame_equal(ref[sources],hold[sources])
        data=[]
        for r in z.itertuples():
            f=CACHE/(str(r.number)+'_'+index+'.npz')
            assert r.hash==hash_file(f)
            with np.load(f) as cols:
                assert list(cols['bands'])==BANDS and list(cols['rules'])==RULES
                np.testing.assert_array_equal(cols['totals'],[getattr(r,k) for k in RULES])
                data.append(cols['frame'])
        yield index,z,np.stack(data,axis=-1)


def masks(x):
    profiles=read(WEIGHTS)
    for split in ['11','12','21','22']:
        e,a=map(int,split)
        g=x['gain'+split].to_numpy()
        l=x['loss'+split].to_numpy()
        kr=x.flag_both.to_numpy()
        ac=x.flag_ac_loss.to_numpy()
        order={'gain':g,'loss':l,'KR':g&kr&~ac,'Ac':g&ac&~kr,'remaining':g&~ac&~kr,
               'KR_distal':g&kr&~ac&x.distal.values,'Ac_distal':g&ac&~kr&x.distal.values}
        for group,sel in order.items():
            w=sel.astype(float)
            assert w.sum()>500
            yield split,group,w/w.sum()
        p=profiles[(profiles.early==e)&(profiles.adult==a)]
        for group,arm in [('KR_balance','case'),('Ac_balance','other')]:
            q=p[p.arm==arm]
            assert q.test_sex.nunique()==2
            np.testing.assert_allclose(q.groupby('test_sex').weight.sum(),1.,atol=1.e-8)
            np.testing.assert_array_equal(q.chrom,x.chrom.iloc[q.site])
            np.testing.assert_array_equal(q.start,x.start.iloc[q.site])
            assert order[group[:2]][q.site].all()
            w=np.bincount(q.site,weights=q.weight/2,minlength=len(x))
            yield split,group,w


def estimates(ch,y,w):
    assert np.isfinite(y).all()
    edges=ch.searchsorted(np.arange(1,21))
    active=np.column_stack([w,w[:,None]*y])
    z=np.stack([active[a:b].sum(0) for a,b in zip(edges[:-1],edges[1:])])
    total=z.sum(0,keepdims=True)
    v=np.concatenate([total,total-z])
    assert v[:,0].min()>0 and abs(v[0,0]-1.)<1.e-6
    return v[:,1:]/v[:,:1]


def run(tag):
    # The richer panel retains the full indices of the frozen design.
    x=pd.read_parquet(W/'retained/acquisition/full_panel.parquet',columns=['chrom','start','flag_both','flag_ac_loss',
        'distal',*['gain'+p for p in ['11','12','21','22']],*['loss'+p for p in ['11','12','21','22']]],use_threads=False)
    pd.testing.assert_frame_equal(x[['chrom','start']],pd.read_parquet(BASE,columns=['chrom','start'],use_threads=False))
    ch=x.chrom.str[3:].astype(int).values
    assert np.diff(ch).min()>=0
    design=list(masks(x))
    stats=defaultdict(list)
    details=[];samples=[];raw_rates={}
    for index,library,raw in read_data(tag):
        for j,rule in enumerate(RULES):
            den=library[rule].to_numpy('i8')
            n=len(library)//2
            assert len(library)==2*n and den.min()>0
            for i,band in enumerate(BANDS):
                if rule!='unique' and band!='near':continue
                count=raw[:,i,j,:]
                cpm=count*(1000./LENGTHS_BP[i])*(1.e6/den)
                c,m=cpm[:,:n].mean(1),cpm[:,n:].mean(1)
                d=np.log2((m+.25)/(c+.25))
                log=np.log2(cpm+.25)
                avg=log[:,n:].mean(1)-log[:,:n].mean(1)
                covered=count.sum(1)>=3*n
                if rule=='unique' and band=='near':
                    raw_rates[index]=dict(ctrl=c,mut=m,logFC=d,coverage=count.sum(1),mean_log=avg)
                    if tag=='ac_2' and index=='lab':
                        # Reproduce every included library against the archived
                        # midpoint table used for the chromatin markers.
                        import readouts
                        stored=readouts.libraries('base').set_index('sample')
                        for k,r in enumerate(library.run):
                            assert den[k]==stored.at[r,'unique']
                            for chrom,ix in x.groupby('chrom',sort=False).indices.items():
                                tab=readouts.genomic_counts(chrom,x.start.values[ix],stored.loc[r],['unique'])
                                np.testing.assert_array_equal(tab[:,1,0],count[ix,k])
                        print('archived AC matches at all positions and each library',flush=True)
                for split,group,w in design:
                    if rule!='unique' and group not in ['KR','Ac','KR_balance','Ac_balance']:continue
                    ii=np.where(w>0)[0]
                    arr=np.column_stack([c[ii],m[ii],d[ii],avg[ii],np.zeros(len(ii)),
                             d[ii]>.5,d[ii]<-.5,covered[ii],covered[ii]&(d[ii]>.5),covered[ii]&(d[ii]<-.5)])
                    val=estimates(ch[ii],arr,w[ii])
                    val[:,4]=np.log2((val[:,1]+.25)/(val[:,0]+.25))
                    key=(index,rule,band,group)
                    stats[key].append(val)
                    data=dict(index=index,rule=rule,band=band,group=group,split=split)
                    details.append(dict(**data,n=len(ii),n3=int(covered[ii].sum()),n_gain=int((covered[ii]&(d[ii]>.5)).sum()),
                        n_loss=int((covered[ii]&(d[ii]<-.5)).sum()),**dict(zip(FIELDS,val[0]))))
                    for k,r in enumerate(library.itertuples()):
                        samples.append(dict(**data,run=r.run,condition=r.condition,cpm=float(w[ii]@cpm[ii,k]),
                             fragments=int(count[ii,k].sum()),denominator=int(den[k])))
                print(tag,index,rule,band,len(details),flush=True)
    summary={key:np.mean(value,axis=0) for key,value in stats.items()}
    assert all(len(q)==4 for q in stats.values())
    for (i,r,b,g),v in list(summary.items()):
        for left,right in [('KR_balance','Ac_balance'),('KR','Ac'),('KR_distal','Ac_distal'),('gain','loss')]:
            if g==left:summary[i,r,b,left+'_minus_'+right]=v-summary[i,r,b,right]
    for (i,r,b,g),v in list(summary.items()):
        if i=='full':summary['full_minus_lab',r,b,g]=v-summary['lab',r,b,g]
    table=[]
    for (idx,spec,band,g),vals in summary.items():
        half=t.ppf(.975,18)*np.std(vals[1:],axis=0)*np.sqrt(18)
        for k,name in enumerate(FIELDS):
            now=vals[0,k]
            table.append(dict(index=idx,filter=spec,band=band,group=g,term=name,
                         value=now,lo=now-half[k],hi=now+half[k]))
    out=pd.DataFrame(table)
    outpath=RESULT/f'paired_{tag}'
    write(out,Path(str(outpath)+'_effects.tsv.gz'))
    write(pd.DataFrame(details),Path(str(outpath)+'_counts.tsv.gz'))
    write(pd.DataFrame(samples),Path(str(outpath)+'_samples.tsv.gz'))
    y=x[['chrom','start']].copy()
    for idx,values in raw_rates.items():
        for k,q in values.items():y[idx+'_'+k]=q
    y.to_parquet(Path(str(outpath)+'_genome.parquet'),compression='zstd',index=False)
    print(out.query("filter=='unique' and band=='near' and term in ['log_ratio','mean_log','aggregate']").pivot(
        index=['term','group'],columns='index',values='value').round(4).to_string(),flush=True)


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('tag',choices=GROUPS)
    run(parser.parse_args().tag)
