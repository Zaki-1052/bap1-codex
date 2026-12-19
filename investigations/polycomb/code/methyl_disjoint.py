# investigations/polycomb/code/methyl_disjoint.py
"""Independent measurements for assignment, starting levels and checking each methyl mark."""
import argparse
from itertools import product

import numpy as np
import pandas as pd

from helpers import TAB,read,write
from cross_design import NoSupport,balance
from methyl_groups import ARM,COMMON,pairs,preparation,tag
from me1_forecast import signals,panels
from me1_within import HALVES,OPPOSITE,delta
from window_rna_test import counts as window_rna,HELD
from window_rna import LIBS
from k36split import rnamatrix
from gene_timing import RGENE

PROGRAMS=['main','control_A','control_B','genes','direct']
SIMPLE=['ub_c','ub_d','ac_c','ac_d','atac_c','hidden','gc','lnref','baseline_k',
        'baseline_m','gene_control','gene_pos','ln_gene_length']


def roster_genes(d):
    # Original one-center-per-gene contrast. The 760 genes were chosen before
    # measuring the H3K27me1 assignments or this four-group comparison.
    q=read(TAB/'timing_genes.tsv.gz').set_index('landmark')
    fixed=read(TAB/'timing_gene_weights.tsv.gz')
    s=fixed[fixed.contrast.eq('expressed')].set_index('landmark')
    y=q.loc[s.index]
    assert len(s)==760 and y.ensembl.is_unique and y.id10.is_unique
    assert y.baseMean.ge(100).all() and y.id10.equals(s.id10)
    ix=pd.Index(d.landmark).get_indexer(s.index)
    assert ix.min()>=0
    np.testing.assert_array_equal(y.center,d.center.to_numpy()[ix])
    np.testing.assert_array_equal(y.chrom,d.chrom.to_numpy()[ix])
    public=read(RGENE/'public_rnaseq_biology.tsv').set_index('public_name').loc[LIBS]
    x=read(RGENE/'salmon_joint_unadjusted_normalized_counts.tsv').set_index('gene_id').loc[y.id10,public.accession]
    vals=np.log2(x.to_numpy(dtype='f8')+.5)
    assert vals.shape==(760,14) and np.isfinite(vals).all()
    info=y.reset_index()[['landmark','ensembl','id10','name','length','pos','log2_adult_genotype','log2_early_genotype']]
    info['gene_control']=vals[:,[0,1,3]].mean(axis=1)
    return ix,info,vals


def source(program):
    d,m,k=preparation()
    raw,meta=panels(d,'map30')
    _,_,ac=signals(d,'ac','map30')
    tx,local,_,_=window_rna()
    i=pd.Index(tx.landmark).get_indexer(d.landmark)
    assert i.min()>=0
    loc=np.log2(.25+local[i])
    broad=rnamatrix(d).reshape(len(d),14)
    follow=dict(held_local_ctrl=loc[:,HELD[:4]].mean(axis=1),held_broad_ctrl=broad[:,HELD[:4]].mean(axis=1),
                held_rna_local=delta(loc[:,HELD]),held_rna_broad=delta(broad[:,HELD]),
                ac_control_counts=ac[:,:5].mean(axis=1),ac_mutant_counts=ac[:,5:].mean(axis=1))
    if program=='genes':
        selected,g,tx=roster_genes(d)
        d=d.iloc[selected].copy().reset_index(drop=True)
        assert d.landmark.equals(g.landmark)
        m=m[selected];k=k[selected]
        follow={key:y[selected] for key,y in follow.items()}
        d['gene_control']=g.gene_control
        d['gene_pos']=g.pos
        d['ln_gene_length']=np.log(g.length)
        follow['held_gene_ctrl']=tx[:,HELD[:4]].mean(axis=1)
        follow['held_gene_RNA']=delta(tx[:,HELD])
        follow['joint_gene_RNA']=g.log2_adult_genotype
        write(g,TAB/'methyl_disjoint_genes.tsv')
    elif program.startswith('control_'):
        baseline=program[-1]
        for lab,values in raw.items():
            d[lab+'_initial']=np.log2(values[:,HALVES[baseline][:2]]+.25).mean(axis=1)
            follow[lab+'_reserved']=np.log2(values[:,HALVES[OPPOSITE[baseline]][:2]]+.25).mean(axis=1)
    elif program=='direct':
        _,_,ub=signals(d,'ub','map30')
        assert ub.shape==(len(d),12)
        for label,v in [('ac',ac),('ub',ub)]:
            for j in range(v.shape[1]):
                d['cpm_'+label+str(j)]=v[:,j]
                d['log_'+label+str(j)]=np.log2(.25+v[:,j])
            n=v.shape[1]//2
            follow[label+'_control_counts']=v[:,:n].mean(axis=1)
            follow[label+'_mutant_counts']=v[:,n:].mean(axis=1)
    elif program!='main':
        raise ValueError(program)
    return d,m,k,pd.DataFrame(follow)


def select_me1(m):
    assert m.shape[1:]==(2,4)
    for left,right,swap in product([0,1],[2,3],[0,1]):
        selected=np.array([left,right])
        remain=np.setdiff1d(np.arange(4),selected)
        base=remain[swap]
        held=remain[1-swap]
        assert len(set([left,right,base,held]))==4
        earlier=m[:,0,selected].mean(axis=1)
        change=m[:,1,selected].mean(axis=1)-earlier
        variable={'selected_m':change,'selected_m_sq':change**2,'baseline_m':m[:,0,base],
             'held_control_m':m[:,0,held],'checked_m':m[:,1,held]-m[:,0,held],'assignment_control_m':earlier}
        yield variable,dict(choose_m=tag(selected),baseline_m_id=int(base+1),verify_m=int(held+1))


def specification(d,program):
    if program=='genes':
        names=SIMPLE
    else:
        names=COMMON+['baseline_m']
        if program.startswith('control_'):
            names+=['early_initial','adult_initial']
        if program=='direct':
            # Per-library counts and logs on both acetylation and H2Aub must
            # match in addition to the original supplied plotting-track features.
            extra=[k for k in d if k.startswith(('cpm_ac','log_ac','cpm_ub','log_ub'))]
            assert len(extra)==44
            names+=extra
    return names


def nominate(d,m,k,follow,program):
    x=d[[c for c in d if c in specification(d,program) and c not in ['baseline_k','baseline_m']]].astype(float).copy()
    for split,(terms,ids) in enumerate(select_me1(m)):
        for name,value in terms.items():
            x[name]=value
        for fold,(picked,ctrl,check) in enumerate(pairs('balanced')):
            assert len(set(np.r_[picked,ctrl,check]))==6
            x['baseline_k']=k[:,0,ctrl].mean(axis=1)
            x['selected_k']=(k[:,1,picked]-k[:,0,picked]).mean(axis=1)
            x['selected_k_sq']=x.selected_k**2
            x['checked_k']=(k[:,1,check]-k[:,0,check]).mean(axis=1)
            x['held_control_k']=k[:,0,check].mean(axis=1)
            a=x.selected_m.median();b=x.selected_k.median()
            groups=2*(x.selected_m>a).astype(int)+(x.selected_k>b).astype(int)
            record=dict(split=split,fold=fold,**ids,choose_k=tag(picked),baseline_k_ids=tag(ctrl),verify_k=tag(check),
                        threshold_m=a,threshold_k=b)
            yield x,groups.to_numpy(),record


def run(program):
    d,m,k,follow=source(program)
    common=specification(d,program)
    threshold=20. if program=='genes' else 40.
    records=[];balance_check=[];unsupported=[];parts=[];foldinfo=[]
    selected=['selected_m','selected_m_sq','selected_k','selected_k_sq','baseline_m','baseline_k','checked_m','checked_k',
              'held_control_m','held_control_k','assignment_control_m','ub_d','ac_d','hidden']
    for x,groups,info in nominate(d,m,k,follow,program):
        try:
            result=balance(x,groups,common=common,within_u=['selected_m','selected_m_sq'],
                           within_k=['selected_k','selected_k_sq'],min_ess=threshold)
        except NoSupport as why:
            unsupported.append(dict(**info,error=str(why)))
            continue
        w=result.weights
        z=pd.concat([x[selected],follow],axis=1)
        assert z.columns.is_unique and np.isfinite(z.to_numpy()).all()
        matrix=w.T@z.to_numpy(dtype='f8')
        balance_check.append(dict(**info,**result.status))
        for j,arm in enumerate(ARM):
            records.append(dict(**info,group=arm,n=(groups==j).sum(),ess=1./(w[:,j]@w[:,j]),
                  **dict(zip(z.columns,matrix[j],strict=True))))
        parts.append(w)
        foldinfo.append(info['split'])
        if info['fold']==35:
            print(program,info['split'],'retained',len(parts),'failed',len(unsupported),flush=True)
    if len(parts)+len(unsupported)!=288:
        raise ValueError('wrong assignment total')
    prefix='methyl_disjoint_'+program+'_'
    bad=pd.DataFrame(unsupported) if unsupported else pd.DataFrame(columns=['split','fold','error'])
    write(bad,TAB/(prefix+'unsupported.tsv'))
    if not parts:
        print('No supported four-group contrast',program,flush=True)
        return
    chk=pd.DataFrame(balance_check)
    res=pd.DataFrame(records)
    write(chk,TAB/(prefix+'balance.tsv'))
    write(res,TAB/(prefix+'assignments.tsv.gz'))
    f=np.asarray(foldinfo)
    avg=[]
    for i in [-1,*sorted(set(foldinfo))]:
        vv=parts if i<0 else [v for j,v in enumerate(parts) if f[j]==i]
        vals=np.mean(vv,axis=0)
        np.testing.assert_allclose(vals.sum(axis=0),1.,atol=1.e-7)
        avg.append(pd.DataFrame(vals,columns=ARM).assign(landmark=d.landmark,split=i,used=len(vv)))
    write(pd.concat(avg,ignore_index=True),TAB/(prefix+'weights.tsv.gz'))
    print('Coverage',program,'total',len(parts),'of 288','min ESS',chk.minimum_ess.min(),flush=True)
    print(res.groupby('group')[['n','ess',*selected,*follow.columns]].mean().round(5).to_string())


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('program',choices=PROGRAMS)
    run(a.parse_args().program)

