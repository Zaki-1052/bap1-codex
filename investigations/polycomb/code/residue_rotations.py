# investigations/polycomb/code/residue_rotations.py
"""Test the three-marker / gene RNA comparison over the same 144 library assignments.

Each fit uses 760 one-per-gene positions or the 701 with complete positional
data. The overlapping splits diagnose sensitivity, never sample count.
"""
import hashlib
from itertools import product
import warnings

import numpy as np
import pandas as pd

from branches import BalanceFailure,PerfectSeparationWarning,weigh
from gene_timing import designs
from helpers import TAB,read,write,hash_file
from k36_six import pairs
from methyl_age import LIBS,HELD
from methyl_groups import tag
from residue_genes import sources,markers,profiles,rna,BASIC,HISTONE
from side_evidence import chromosome_draws
from substrate import frequencies

INPUT=TAB/'rebalance'
OTHER={6:('K36me2',['all_me1','all_tri']),5:('K36me3',['all_me1','all_k']),3:('K27me1',['all_tri','all_k'])}


def signals(d):
    source=read(INPUT/'inventory.tsv').set_index('name')
    path=INPUT/'arrays.npz'
    assert hash_file(path)==source.at[path.name,'sha256']
    with np.load(path,allow_pickle=False) as data:
        idx=pd.Index(data['landmark']).get_indexer(d.landmark)
        assert min(idx)>=0 and len(set(idx))==len(d)
        np.testing.assert_array_equal(d.center,data['center'][idx])
        k,m,h=[data[q][idx] for q in ['k','m','k36me3']]
    def effect(values):
        return values[:,1]-values[:,0]
    for v,name in [(k,'all_k'),(m,'all_me1'),(h,'all_tri')]:
        np.testing.assert_allclose(effect(v).mean(axis=1),d[name],atol=1.e-8)
    return effect(k),effect(m),effect(h)


def assignments(d):
    k,m,h=signals(d)
    n=0
    for i,j in product([0,1],[2,3]):
        sel=np.array([i,j])
        rest=np.setdiff1d(np.arange(4),sel)
        for kd,kt,check in pairs('balanced'):
            a=m[:,sel].mean(axis=1);b=m[:,rest].mean(axis=1)
            c=k[:,kd].mean(axis=1);z=k[:,check].mean(axis=1)
            u=h[:,kt].mean(axis=1);v=h[:,check].mean(axis=1)
            if n==0:
                for x,y in [(a,'use_me1'),(b,'held_me1'),(c,'use_k'),(z,'held_k'),(u,'use_tri'),(v,'held_tri')]:
                    np.testing.assert_allclose(x,d[y],atol=1.e-8)
            s=(a<-.25)&(b<-.25)
            t=(u<-.1)&(v<-.1)
            r=(c>.1)&(z>.1)
            bits=4*s.astype('i8')+2*t.astype('i8')+r.astype('i8')
            if n==0:
                np.testing.assert_array_equal(bits==7,d.confirmed.eq('higher'))
            other={6:((c<-.1)&(z<-.1),(c>.1)^(z>.1)),
                   5:((u>.1)&(v>.1),(u<-.1)^(v<-.1)),
                   3:((a>.25)&(b>.25),(a<-.25)^(b<-.25))}
            stamp=dict(split=n,me1=tag(sel),me1_hold=tag(rest),di=tag(kd),tri=tag(kt),check=tag(check))
            yield stamp,bits,other
            n+=1
    assert n==144


def estimates(d,meta,raw):
    chosen=meta.stage.eq('p12')|meta.public_name.isin([LIBS[i] for i in HELD])
    s=meta[chosen].reset_index(drop=True)
    x=designs(s)
    beta=np.linalg.lstsq(x,raw[:,chosen.to_numpy()].T,rcond=None)[0]
    q=pd.DataFrame(dict(early=beta[-2],adult=beta[-2]+beta[-1],age=beta[-1],
           down=d.adult_genotype_down.astype(float),up=d.adult_genotype_up.astype(float),
           gene_model=d.log2_adult_genotype,body_ac=d.ac_d,body_ub=d.ub_d))
    for key in ['adult','ac']:
        q[key+'_local']=d[key+'_local_delta']
        q[key+'_start']=d[key+'_tss_delta']
        q[key+'_location']=q[key+'_local']-q[key+'_start']
    return q


def fit(x,group,reference,rule,fields):
    ix=group|reference
    assert not (group&reference).any()
    n1=int(group.sum());n0=int(reference.sum())
    if min(n1,n0)<10 or min(x.chrom[group].nunique(),x.chrom[reference].nunique())<6:
        raise BalanceFailure('Fewer than 10 genes or 6 represented chromosomes')
    design=[] if rule=='direct' else BASIC+HISTONE+(fields if rule=='plus' else [])
    with warnings.catch_warnings():
        warnings.simplefilter('error',PerfectSeparationWarning)
        a,b,q=weigh(group[ix],x.loc[ix,design].astype(float).reset_index(drop=True))
    w=np.zeros((len(x),2))
    w[ix]=np.column_stack([a,b])
    eff=1./(w*w).sum(axis=0)
    if min(eff)<15. or w.max()>.15:
        raise BalanceFailure('Fewer than 15 effective genes or maximum weight above .15')
    if design:
        np.testing.assert_allclose((w[:,0]-w[:,1])@x[design].to_numpy(dtype=float),0.,atol=1.e-6)
    key=dict(upper_ess=eff[0],lower_ess=eff[1],max_weight=w.max(),smd=q.weighted_smd.abs().max() if len(q) else 0.)
    return w,key


def sensitivity(values,w):
    # Drop one gene from each summary, rescaling only the remaining mass.
    effects=w.T@values.to_numpy()
    main=effects[0]-effects[1]
    u=(effects[0]-w[:,0,None]*values.to_numpy())/(1.-w[:,0,None])
    v=(effects[1]-w[:,1,None]*values.to_numpy())/(1.-w[:,1,None])
    return {name+suffix:value for suffix,z in [('',main),('_least',(u-v).min(axis=0)),
                  ('_largest',(u-v).max(axis=0))] for name,value in zip(values,z,strict=True)}


def counts(d,bits,opposite):
    out=[]
    for n in range(8):
        use=bits==n
        x=d[use]
        record=dict(code=n,me1=bool(n&4),tri=bool(n&2),di=bool(n&1),n=len(x),
                    RNA_down=x.adult_genotype_down.sum(),RNA_up=x.adult_genotype_up.sum(),
                    RNA_negative=x.adult_genotype_negative.sum(),mean_RNA=x.log2_adult_genotype.mean(),
                    H3K27me3_gain=x.gain.sum(),H3K27me3_loss=x.loss.sum(),H3K27me3_above=x.above.sum(),
                    H3K27me3_below=x.below.sum())
        if n in OTHER:
            record['unconfirmed']=OTHER[n][0]
            opposite_both,single=opposite[n]
            record.update(opposite_both=int((opposite_both&use).sum()),only_one=int((single&use).sum()),
                   neither_other=int((~(opposite_both|single)&use).sum()))
        out.append(record)
    assert sum(r['n'] for r in out)==760
    return pd.DataFrame(out)


def main():
    z,meta,raw,prior=sources('initial')
    source=read(TAB/'residue_genes_initial_locations.tsv').set_index('landmark').loc[z.landmark].reset_index()
    assert source.id10.equals(z.id10)
    v=estimates(source,meta,raw)
    nominations=list(assignments(source))
    all_hits=np.stack([t[1]==7 for t in nominations])
    np.testing.assert_array_equal(all_hits.sum(axis=0),source.verified_higher)
    all_patterns=np.stack([t[1] for t in nominations]).T
    combined=pd.concat([source[['landmark','id10','gene','verified_higher']],pd.DataFrame(
            all_patterns,columns=[f'code_{i}' for i in range(len(nominations))])],axis=1)
    write(combined,TAB/'residue_rotation_codes.tsv.gz')
    write(counts(source,nominations[0][1],nominations[0][2]),TAB/'residue_rotation_combinations.tsv')
    recorded=read(TAB/'residue_genes_initial_weights.tsv.gz')
    comparisons=[];errors=[];all_weights=[]
    rna_values=[];rna_samples=[];measures=[];marklib=[];rates=[];tests=[]
    for scope in ['all','located']:
        use=source.at_701.to_numpy() if scope=='located' else np.ones(len(source),bool)
        x=source[use].reset_index(drop=True)
        fields=['early','adult','age','down','up','gene_model','body_ac','body_ub']
        functions=v.loc[use,fields if scope=='all' else list(v)].reset_index(drop=True)
        assert np.isfinite(functions.to_numpy()).all()
        if scope=='located':
            assert 'adult_location' in functions
            panel=markers(x,'initial')
        fn=chromosome_draws(x.chrom.to_numpy())
        registry={}
        for tag0,patterns,other in nominations:
            selected=patterns[use]==7
            ref={'rest':(~selected,[])}
            if tag0['split']==0:
                for n,(name,variables) in OTHER.items():
                    ref['without_'+name]=(patterns[use]==n,variables)
            for label,(control,extra) in ref.items():
                for rule in ['direct','matched']+(['plus'] if extra else []):
                    test=dict(population=scope,reference=label,method=rule)
                    stamp=dict(**test,**tag0,n_high=int(selected.sum()),n_low=int(control.sum()),
                         key=hashlib.sha256(selected.tobytes()).hexdigest())
                    try:
                        w,q=fit(x,selected,control,rule,extra)
                    except (BalanceFailure,PerfectSeparationWarning) as e:
                        errors.append(dict(**stamp,why=str(e)))
                        continue
                    if tag0['split']==0 and label=='rest':
                        old=recorded[(recorded.population==scope)&(recorded.method==rule)&
                              (recorded.selection=='confirmed')&(recorded.reference=='others')].set_index('id')
                        np.testing.assert_allclose(w,old.loc[x.id10,['higher','comparison']],atol=1.e-8)
                    effect=sensitivity(functions,w)
                    comparisons.append(dict(**stamp,**q,**effect))
                    registry.setdefault((label,rule),[]).append(w)
        for (label,rule),members in registry.items():
            tag1=dict(population=scope,method=rule,reference=label)
            n=len(members)
            summary=pd.DataFrame([r for r in comparisons if r['population']==scope and r['reference']==label and r['method']==rule])
            tests.append(dict(**tag1,n=n,n_unique=summary.key.nunique(),min_high=summary.n_high.min(),
                              max_high=summary.n_high.max(),min_ess=summary.upper_ess.min(),max_weight=summary.max_weight.max()))
            if label=='rest' and n<144:
                print('No pooled estimate',tag1,n,flush=True)
                continue
            w=np.mean(members,axis=0)
            if (fn(w)<=0).any():
                raise ValueError(('An empty chromosome draw',tag1))
            all_weights.append(pd.DataFrame(dict(landmark=x.landmark,id10=x.id10,higher=w[:,0],comparison=w[:,1])).assign(**tag1))
            values,library=rna(x,meta,raw[use],prior[use],w,fn,tag1)
            rna_values.extend(values);rna_samples.extend(library)
            for field in ['adult_genotype_up','adult_genotype_down','adult_genotype_negative','genotype_age_interaction_down']:
                freq,_=frequencies(x,w,x[field].to_numpy(dtype=float),dict(**tag1,event=field),fn)
                rates.append(freq)
            if scope=='located':
                rows,libs=profiles(x,panel,w,fn,tag1)
                measures.extend(rows);marklib.extend(libs)
            print(scope,label,rule,'complete fits',n,flush=True)
    fail=pd.DataFrame(errors) if errors else pd.DataFrame(columns=['population','reference','method','split','why'])
    all_attempts=len(comparisons)+len(fail)
    assert all_attempts==2*(144*2+3*3),all_attempts
    summaries=pd.DataFrame(rna_values)
    for k,table in [('assignments.tsv.gz',pd.DataFrame(comparisons)),('unsupported.tsv',fail),
        ('weights.tsv.gz',pd.concat(all_weights,ignore_index=True)),('support.tsv',pd.DataFrame(tests)),
        ('rna.tsv',summaries),('rna_samples.tsv.gz',pd.concat(rna_samples,ignore_index=True)),
        ('markers.tsv',pd.DataFrame(measures)),('marker_samples.tsv.gz',pd.concat(marklib,ignore_index=True)),
        ('events.tsv',pd.DataFrame(rates))]:
        write(table,TAB/('residue_rotation_'+k))
    print(summaries[(summaries.arm=='difference')&(summaries.population=='all')&(summaries.library_set=='held')][
           ['reference','method','age','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    main()
