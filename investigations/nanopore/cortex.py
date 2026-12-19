# investigations/nanopore/cortex.py
"""Cross the trajectory-defining tissue with the independent assay measuring stranded H."""
import argparse
from time import monotonic
from data import (np,pd,TAB,read,write,W,R,AUTO,profiles,verify,hash_file,ACQ,LABELS)
from design import read_chrom,predictor,sites,safe_ratio,Design
from ace_counts import load as ace_load
from summarize import interval
from regions import SPLITS

LIPATH=W/'retained/ring_dna/li'
LI=[f'GSM{j}' for j in [6346236,6346237,*range(5050891,5050897)]]
CHANNELS=['CBM2_H','CBM3_H','nanopore_H','ACE_H','ACE_minus_nanopore_H','ACE_depth','nanopore_depth',
          'nanopore_T','ESC_H','TKO_H','Li_P0','Li_P39','Li_change']
PRED=LABELS+['shifted_TM']
N=len(PRED)


def verify_li():
    cohort=read(R/'investigations/ring_dna/results/li_methylc_sources.tsv').set_index('gsm').loc[LI]
    archived=read(R/'investigations/valleys/results/li_all_sources.tsv').set_index('gsm').loc[LI]
    assert cohort.published.all() and cohort.assembly.eq('mm10').all()
    assert cohort['sample'].str.contains('Sex: male').all()
    assert cohort.pooled.tolist()==[2,2]+[1]*6
    assert cohort.title.tolist()==[f'MethylC-seq_{age}_Control_rep{i+1}' for age,n in [('P39',2),('P0',6)] for i in range(n)]
    assert cohort.url.tolist()==archived.allc.tolist() and cohort.title.tolist()==archived['sample'].tolist()
    records=[]
    for k in LI:
        source=LIPATH/f'{k}.npz'
        assert hash_file(source)==archived.at[k,'sha256']
        records.append(dict(gsm=k,series=cohort.at[k,'series'],title=cohort.at[k,'title'],animals=cohort.at[k,'pooled'],
                            sha256=archived.at[k,'sha256'],original=cohort.at[k,'url']))
    write(pd.DataFrame(records),TAB/'li_inputs.tsv')


def capture(c,d):
    meta=read(ACQ/'tiles.tsv').set_index('chrom').loc[c]
    master=W/'retained/cg'/f'{c}.npz'
    assert hash_file(master)==meta.grid
    with np.load(master) as f:pos=f['pos']
    ix=np.searchsorted(pos,d['pos'])
    np.testing.assert_array_equal(pos[ix],d['pos'])
    fields=[]
    for k in LI:
        with np.load(LIPATH/f'{k}.npz') as f:r=f[c]
        assert r.shape==(len(pos),2) and np.all((r[:,1]>=r[:,0])&(r[:,0]>=0))
        fields.append(r[ix])
    counts=np.stack(fields,axis=1)
    depth=counts[:,:,1]
    ok=(depth[:,:2].min(1)>=5)&(depth[:,2:].min(1)>=2)
    g=d['region']
    nt=len(d['start'])
    n=np.bincount(g[ok],minlength=nt)
    v=safe_ratio(counts[:,:,0],depth)*100.
    assert np.all((v>=0)&(v<=100.000001))
    means=np.column_stack([safe_ratio(np.bincount(g[ok],weights=y[ok],minlength=nt),n) for y in v.T])
    file=W/'retained/acquisition/tiles'/f'{c}.parquet'
    assert hash_file(file)==meta.sha256
    x=pd.read_parquet(file,columns=['start','n','clean','wide'],use_threads=False)
    x=x[x.clean&x.n.ge(5)]
    np.testing.assert_array_equal(x.start.values,d['start'])
    good=x.wide.values&(n>=5)
    print(c,'Li-covered sites',ok.sum(),'eligible tiles',good.sum(),flush=True)
    return ok,good,means,v


def populations(d,good,means):
    late=means[:,:2].mean(1)
    early=means[:,2:].mean(1)
    change=late-early
    primary={'loss':change<=-20,'gain':change>=20,'stable':np.abs(change)<=5}
    main=(np.arange(2,8),np.array([0,1]))
    for group,choice in primary.items():yield 'Li_'+group,'00',good&choice,main
    for lo,hi,label in [(0.,40.,'lt40'),(40.,60.,'40to60'),(60.,101.,'ge60')]:
        yield 'Li_loss_'+label,'00',good&primary['loss']&(late>=lo)&(late<hi),main
    for key in SPLITS:
        a,b=map(int,key)
        p0=np.arange(a+1,8,2)
        test0=np.arange(4-a,8,2)
        test39=np.array([2-b])
        assert sorted(np.r_[p0,test0])==list(range(2,8)) and 2-b!=b-1
        contrast=means[:,b-1]-means[:,p0].mean(1)
        screen={'loss':contrast<=-20,'gain':contrast>=20,'stable':np.abs(contrast)<=5}
        for name in primary:
            yield 'Li_split_'+name,key,good&screen[name],(test0,test39)
            yield 'Cb_'+name,key,good&d['groups'][name,key],main
        for lg,cg in [('loss','loss'),('loss','stable'),('stable','loss')]:
            yield 'Li_'+lg+'_Cb_'+cg,key,good&primary[lg]&d['groups'][cg,key],main


def observed(d,values,idx,li,held,esc):
    raw=d['mouse'][idx]
    n=raw[:,:,:,:3].sum(axis=3)
    ont=100*raw[:,:,:,0]/n
    ace=values[idx]
    h=100.*safe_ratio(ace[:,:,:,0],ace[:,:,:,1])
    assert n.min()>=10 and ace[:,0,:,1].min()>=5
    if esc:assert np.min(ace[:,:,:,1])>=5
    else:h[:,1:,:]=0
    averages=ont.mean(1)
    measure=np.stack([ont[:,0],ont[:,1],averages,h[:,0],h[:,0]-averages,ace[:,0,:,1],
                      n.mean(1),100.*(raw[:,:,:,:2].sum(axis=3)/n).mean(1),h[:,1],h[:,2]],axis=-1)
    key0,key39=held
    p0=li[idx][:,key0].mean(1)
    p39=li[idx][:,key39].mean(1)
    y=np.column_stack([measure.mean(1),p0,p39,p39-p0])
    # Only the external H and depth measurements have separate strand values in these inputs.
    oriented=np.column_stack([measure[:,0]-measure[:,1],np.zeros((len(idx),3))])
    return y,oriented


def collect():
    verify_li()
    prof=profiles()
    rows=[]
    stats=[]
    for c in AUTO:
        start=monotonic()
        d=read_chrom(c)
        ok,good,means,li=capture(c,d)
        g=d['region']
        raw=np.stack([ace_load(c,k)[d['index']] for k in ['WT.Neuron','WT.ESC','TetTKO.ESC']],axis=1)
        screen=ok&(d['minimum']>=5)&(raw[:,0,:,1].min(1)>=5)
        choices={'neuron':screen,'all_ACE':screen&(raw[:,:,:,1].min(axis=(1,2))>=5)}
        for support,valid in choices.items():
            eligible=sites(d,valid)
            for group,key,mask,h in populations(d,good,means):
                if support=='all_ACE' and (group.startswith('Li_split') or '_Cb_' in group):continue
                use=np.flatnonzero(mask[g]&eligible)
                if len(use)<2:continue
                loc=g[use]
                y,u=observed(d,raw,use,li,h,support=='all_ACE')
                for kind,target in [('dyad',y),('strand',u)]:
                    x=np.column_stack([predictor(prof,d['words'][use],kind),
                                       predictor(prof,d['shift'][use],kind)[:,2]])
                    fit=Design(kind,x,loc)
                    out=np.zeros((N+1,N+len(CHANNELS)+1))
                    out[:N,:N]=fit.cov
                    out[:N,N:-1]=fit.weighted_x.T@target
                    out[-1,N:-1]=fit.weight@target
                    out[-1,-1]=fit.weight.sum()
                    assert np.isfinite(out).all() and abs(out[-1,-1]-fit.units)<1.e-6
                    stats.append(out)
                    rows.append(dict(chrom=c,version=support,kind=kind,group=group,split=key,
                                     eligible_tiles=good.sum(),selected_tiles=mask.sum(),tiles=fit.units,dyads=len(use)))
        print(c,len(rows),round(monotonic()-start,1),'s',flush=True)
        del d
    write(pd.DataFrame(rows),TAB/'cortex_index.tsv.gz')
    np.savez_compressed(TAB/'cortex_moments.npz',values=np.stack(stats),pred=PRED,channels=CHANNELS)


def fit(data,kind):
    den=data[...,-1,-1]
    assert np.min(den)>0
    out={'mean':data[...,-1,N:-1]/den[...,None]}
    adjustment=['A','B','D1']+(['gc','extra_cg'] if kind=='dyad' else [])
    for name,cols in [('common',['TM',*adjustment]),('formation',['E1',*adjustment]),
                     ('marginal',['TM']),('negative',['shifted_TM'])]:
        idx=[PRED.index(k) for k in cols]
        xx=data[...,idx,:][...,:,idx]
        xy=data[...,idx,N:-1]
        assert np.max(np.linalg.cond(xx))<1.e4
        beta=np.linalg.solve(xx,xy)
        out[name+'_'+cols[0]]=beta[...,0,:]
        if name=='common':out['common_A']=beta[...,1,:]
    return out


def summarize():
    meta=read(TAB/'cortex_index.tsv.gz',dtype={'split':str})
    with np.load(TAB/'cortex_moments.npz') as f:
        assert f['channels'].tolist()==CHANNELS and f['pred'].tolist()==PRED
        raw=f['values']
    vals=[]
    gaps=[]
    counts=[]
    for (version,kind),tab in meta.groupby(['version','kind']):
        output={}
        allowed=[i for i,k in enumerate(CHANNELS)
                 if not (k in ['ESC_H','TKO_H'] and version=='neuron') and not (k.startswith('Li') and kind=='strand')]
        def report(dest,label,estimate):
            for statistic,arr in estimate.items():
                q=interval(arr)
                for j in allowed:
                    dest.append(dict(version=version,kind=kind,group=label,estimate=statistic,
                                     measure=CHANNELS[j],**{k:v[j] for k,v in q.items()}))
        for group,subset in tab.groupby('group'):
            keys=sorted(subset.split.unique())
            assert keys in [['00'],SPLITS]
            idx=pd.MultiIndex.from_product([keys,AUTO])
            pos=subset.set_index(['split','chrom']).index.get_indexer(idx)
            block=np.zeros((len(idx),*raw.shape[1:]))
            block[pos>=0]=raw[subset.index.to_numpy()[pos[pos>=0]]]
            block=block.reshape(len(keys),19,*raw.shape[1:])
            full=block.sum(axis=1,keepdims=True)
            totals=np.concatenate([full,full-block],axis=1)
            results=fit(totals,kind)
            output[group]=results
            report(vals,group,results)
            m=subset.groupby('split')[['eligible_tiles','selected_tiles','tiles','dyads']].sum()
            for split,row in m.iterrows():
                counts.append(dict(version=version,kind=kind,group=group,split=split,**row.to_dict()))
        def linear(weights):
            return {k:sum(w*output[g][k] for g,w in weights.items()) for k in output['Li_loss']}
        for prefix in ['Li','Cb','Li_split']:
            if prefix+'_loss' in output:
                report(gaps,prefix+'_loss_minus_stable',linear({prefix+'_loss':1,prefix+'_stable':-1}))
        report(gaps,'Li_loss_minus_Cb_loss',linear({'Li_loss':1,'Cb_loss':-1}))
        report(gaps,'Li_loss_vs_stable_minus_Cb_loss_vs_stable',
               linear({'Li_loss':1,'Li_stable':-1,'Cb_loss':-1,'Cb_stable':1}))
    write(pd.DataFrame(counts),TAB/'cortex_support.tsv')
    result=pd.DataFrame(vals)
    write(result,TAB/'cortex.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(gaps),TAB/'cortex_contrasts.tsv',float_format='%.10g')
    show=result[(result.version=='neuron')&result.estimate.eq('common_TM')]
    print(show.pivot(index=['kind','group'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['all','summary'])
    if ap.parse_args().mode=='all':collect()
    summarize()
