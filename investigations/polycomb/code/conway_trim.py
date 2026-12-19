# investigations/polycomb/code/conway_trim.py
"""Check mESC adapter detections and the sensitivity of the EV K36–K27 result.

Use original selection and normalizations. The no-ubiquitin comparison drops
the exposure filter and matching terms that depend on H2AK119ub. The second
diagnostic restricts the original fixed weights to nonterminal windows away
from a pair of canonical telomeric repeats. Neither changes a read.
"""
import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import pysam

from branches import BalanceFailure,PerfectSeparationWarning
from conway_counts import READ_DATA,PROFILE
from conway_contrasts import Panel,choose,design
from conway_specificity import split,measured,save_effects
from helpers import AUTO,FA,LENGTHS,HERE,TAB,read,write,hash_file


def adapter(text,mate):
    label=f'Detecting adapter sequence for read{mate}...'
    assert text.count(label)==1
    rows=text.split(label)[1].splitlines()[1:7]
    for x in rows:
        if re.fullmatch(r'[ACGTN]+',x):
            return x
        if x==f'No adapter detected for read{mate}':
            return 'none'
    raise ValueError(('Unrecognized fastp adapter report',rows))


def telomeric(seq):
    if seq=='none' or len(seq)<12:
        return False
    return any(seq in repeat*(len(seq)//6+2) for repeat in ['TTAGGG','CCCTAA'])


def metric(text,name):
    obs=re.findall('^'+re.escape(name)+r': ([0-9]+)$',text,flags=re.MULTILINE)
    if len(obs)!=1:
        raise ValueError((name,obs))
    return int(obs[0])


def audit(panel):
    # One logged stage can include a second, disjoint sample preparation.
    # Seek the actual fastp invocation and the proof of the matching run.
    found={}
    records=set(panel.meta.run_accession)
    for path in sorted((HERE/'logs').glob('*.log')):
        with path.open(errors='replace') as f:
            head=[f.readline() for _ in range(3)]
            if 'CONWAY_REFERENCE=full' not in head[2] or not re.search(r'conway_(?:align|interleaved)\.py',head[2]):
                continue
            text=f.read()
        runs=set(re.findall(r'/fastp -i [^ ]*/conway_full/(SRR\d+)/selected1\.fq ',text))
        if not runs:
            continue
        assert len(runs)==1
        name=runs.pop()
        if name not in records:
            continue
        # If the concurrent mapper was interrupted, use the completed trim
        # proof and hashes. Do not rely on an exit of the whole stage.
        proof=READ_DATA/(name+'_trim.json')
        note=json.loads(proof.read_text())
        post=note['after_pairs']
        if (name+' trimmed '+str(post)) not in text:
            continue
        assert all(k in text for k in note['trimmed'])
        s=note['summary']
        assert s['before_filtering']['total_reads']==2*note['n']
        assert s['after_filtering']['total_reads']==2*post
        assert metric(text,'reads passed filter')==2*post
        a1=adapter(text,1);a2=adapter(text,2)
        short=metric(text,'reads failed due to too short')
        assert short==note['filtering']['too_short_reads']
        n=metric(text,'reads with adapter trimmed')
        trimmed=metric(text,'bases trimmed due to adapters')
        item=dict(run_accession=name,read1=a1,read2=a2,
                repeat1=telomeric(a1),repeat2=telomeric(a2),version=s['fastp_version'],
                pairs_selected=note['n'],pairs_after=post,pairs_lost=note['n']-post,
                fraction_lost=1.-post/note['n'],reads_short=short,reads_adapter=n,
                fraction_adapter=n/(2*note['n']),bases_adapter=trimmed,proof_sha=hash_file(proof))
        if name in found:
            assert all(item[k]==found[name][k] for k in item)
        found[name]=dict(**item,execution=path.name)
    if records!=set(found):
        raise ValueError(('Missing trim completion evidence',sorted(records-set(found))))
    m=panel.meta[['gsm','cell','rep','mark','run_accession','title']]
    t=m.merge(pd.DataFrame(found.values()),on='run_accession',how='left',validate='1:1')
    assert t.gsm.equals(m.gsm) and len(t)==len(panel.meta)
    print('Libraries with repeat detections',flush=True)
    print(t[t.repeat1|t.repeat2][['gsm','cell','rep','mark','repeat1','repeat2',
                                  'fraction_adapter','fraction_lost']].round(5).to_string(index=False))
    write(t,TAB/f'conway_{panel.phase}_trim.tsv')


def regions(panel):
    dest=TAB/'conway_trim_regions.tsv.gz'
    q=panel.d[['chrom','start','end','row']].copy()
    assert (q.end-q.start==50000).all()
    if dest.is_file():
        t=read(dest)
        assert q.equals(t[q.columns])
        return t
    hits=np.zeros(len(q),dtype=int)
    terminal=np.zeros(len(q),dtype=bool)
    with pysam.FastaFile(str(FA)) as fasta:
        for chrom,idx in q.groupby('chrom').indices.items():
            size=LENGTHS[chrom]
            assert fasta.get_reference_length(chrom)==size
            for j in idx:
                a=int(q.start.iat[j]);b=int(q.end.iat[j])
                v=fasta.fetch(chrom,max(a-1000,0),min(b+1000,size)).upper()
                hits[j]=v.count('TTAGGGTTAGGG')+v.count('CCCTAACCCTAA')
                terminal[j]=a<1000000 or b>size-1000000
    use=(hits==0)&~terminal
    assert 0<use.sum()<len(q)
    t=q.assign(telomere_pairs=hits,terminal=terminal,retained=use)
    print('Reference',FA,'retained',int(use.sum()),'of',len(q),flush=True)
    write(t,dest)
    return t


def balanced(panel,condition,mask):
    fit=design(panel,'local',0)
    if condition=='no_ub':
        omit=[k for k in fit if k=='wt_ub' or '_ub_' in k]
        assert set(omit)==set(['wt_ub']+[f'vec_{gt}_ub_{i}{extra}'
                  for gt in ['wt','ko'] for i in range(2) for extra in ['','_log']])
        fit=fit.drop(columns=omit)
        assert all('ub' not in k for k in fit)
    z=panel.change('EV','di')
    pieces=[];support=[]
    for j in (0,1):
        w,stats=split(mask,z[:,j],z[:,1-j],fit)
        pieces.append(w)
        support.append(dict(split=j+1,**stats))
    return np.mean(pieces,axis=0),support


def run(phase):
    assert PROFILE=='full'
    p=Panel(phase,50)
    audit(p)
    regul=regions(p)
    keep=regul.retained.to_numpy()
    labels=pd.Index(AUTO).get_indexer(p.d.chrom)
    master=read(TAB/f'conway_{phase}_50_all_effects.tsv.gz')
    choices=choose(p)
    effects=[];support=[];rates=[];omitted=[];windows=[]
    for name in ['active_all','active_upper','intergenic_upper']:
        mask=np.asarray(choices[name])
        ref={}
        for condition in ['local','no_ub'] if name=='active_all' else ['local']:
            key=dict(selection=name,match=condition)
            try:
                w,stats=balanced(p,condition,mask)
            except (BalanceFailure,PerfectSeparationWarning) as err:
                omitted.append(dict(**key,area='both',reason=str(err)))
                continue
            support.extend([dict(**key,**a) for a in stats])
            for area,eligible in [('all',np.ones(len(w),dtype=bool)),('without_repeats',keep)]:
                stamp=dict(**key,area=area)
                z=w*eligible[:,None]
                present=z.sum(axis=0)
                if min(present)<.15:
                    omitted.append(dict(**stamp,reason='Less than 15 percent of one arm remains'))
                    continue
                z=z/present
                weights=z.T
                ess=1./(z*z).sum(axis=0)
                if min(ess)<20. or max(np.bincount(labels,weights=a).max() for a in weights)>.8:
                    omitted.append(dict(**stamp,reason='Fewer than 20 effective windows or excess single-chromosome support'))
                    continue
                try:
                    result,_=measured(p,z,labels)
                except BalanceFailure as err:
                    omitted.append(dict(**stamp,reason=str(err)))
                    continue
                if condition=='local' and area=='all':
                    matched=master[(master.population=='all')&(master.selection==name)&
                           (master.model=='local')&(master['summary']!='rx_difference')]
                    assert len(matched)==len(result)
                    for row in matched.itertuples(index=False):
                        np.testing.assert_allclose(row.estimate,result[row.summary,row.mark,row.contrast][0],atol=1.e-8)
                ref[condition,area]=result
                effects.extend(save_effects(result,stamp))
                if condition=='no_ub' and ('local',area) in ref:
                    effects.extend(save_effects(result,stamp,'local',ref['local',area]))
                if area!='all' and (condition,'all') in ref:
                    effects.extend(save_effects(result,stamp,'all',ref[condition,'all']))
                rates.append(dict(**stamp,eligible=int((mask&eligible).sum()),n=int(mask.sum()),
                      fraction_high=present[0],fraction_low=present[1],ess_high=ess[0],ess_low=ess[1],
                      ub_imbalance=(z[:,0]-z[:,1])@p.change('EV','ub').mean(axis=1)))
                ix=np.flatnonzero(z.sum(axis=1)>0)
                windows.append(pd.DataFrame(dict(row=ix,high=z[ix,0],low=z[ix,1])).assign(**stamp))
    out=pd.DataFrame(effects)
    skip=pd.DataFrame(omitted) if omitted else pd.DataFrame(columns=['selection','match','area','reason'])
    for label,table in [('effects.tsv',out),('support.tsv',pd.DataFrame(support)),
                        ('weights.tsv.gz',pd.concat(windows,ignore_index=True)),
                        ('rates.tsv',pd.DataFrame(rates)),('unsupported.tsv',skip)]:
        write(table,TAB/f'conway_{phase}_trim_{label}')
    print(out[(out.assay=='tri')&(out['summary']=='ratio')&out.outcome.isin(['EV','rescue','AJ_minus_E14','PCL_minus_TCF'])][
        ['selection','match','area','reference','outcome','estimate','low','high']].round(4).to_string(index=False))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('phase',choices=['first','rescue','all'])
    run(a.parse_args().phase)
