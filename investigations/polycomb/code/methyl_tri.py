# investigations/polycomb/code/methyl_tri.py
"""Challenge the four-arm H3K27me1/K36me2 result with complementary H3K36me3 measurements.

The primary dose definitions never use H3K36me3. An extra adjustment is
made within the original four groups. The K36 assays share mice, so the
two baseline groups keep the additional conditioning separate from both
the animals used to assign K36me2 and those used to verify the ordering.
"""
import argparse

import numpy as np
import pandas as pd

from helpers import TAB,read,write,tracknames
from cross_design import NoSupport,balance
from k36_sensitivity import arr
from k36split import k36matrix
from laas_predict import align as public_profile
from methyl_disjoint import source,specification,nominate,ARM,HALVES,OPPOSITE
from methyl_disjoint_test import setup,readout,chromosome_draws
from me1_forecast import load_panel
from me1_within import interaction
from methyl_readouts import COMPARISONS,summarize
from specificity import group_sites

SUITES={'library':['control','both','control_all','both_all'],
        'public':['public_subset','public_tri'],
        'component':['subtract_A','subtract_B']}


def numbers(code):
    v=np.array([int(x)-1 for x in code.split(',')])
    assert len(v)==2 and v[0] in range(3) and v[1] in range(3,6)
    return v


def crosswalk():
    raw=read(TAB/'k36_metadata.tsv')
    entries=[]
    for tag in ['H3K36me2','H3K36me3']:
        g=raw[raw.mark.eq(tag)].sort_values(['condition','rep']).reset_index(drop=True)
        assert g.rep.to_list()==list(range(1,7))*2
        entries.append(g)
    cols=['tag','sex','birth_YYMMDD','condition','rep']
    assert entries[0][cols].equals(entries[1][cols])
    order=[name for group in ['ctrl','mut'] for name in tracknames('k36me3',group)]
    assert entries[1].track.tolist()==order
    return order


def corrected(d,tri,order):
    # Plot tracks 1+2 are the same adult libraries as public 2+1. Only
    # within-set means enter here. Always withhold the opposite set from fitting.
    q=group_sites().set_index('landmark').loc[d.landmark].reset_index()
    np.testing.assert_array_equal(q.center,d.center)
    raw=arr(q,'k36me3')
    np.testing.assert_allclose(np.log2(1+raw),tri,atol=1.e-7)
    reference=arr(q,'me3')
    lookup=read(TAB/'specificity_empirical.tsv')
    info=read(TAB/'plot_best.tsv')
    for gt in ['ctrl','mut']:
        m=info[info.mark.eq('me3')&info.condition.eq(gt)].sort_values('sheet_rep')
        names=tracknames('me3',gt)
        assert set(m['plot'].iloc[:2])==set(names[:2]) and set(m['plot'].iloc[2:])==set(names[2:])
    variants={};checks=[]
    for j,half in enumerate(['A','B']):
        t=lookup[lookup['mark'].eq('k36me3')&lookup.half.eq(j)].set_index('track',verify_integrity=True).loc[order]
        upper=t.upper.to_numpy().reshape(2,6)
        proxy=reference[:,:,HALVES[half][:2]].mean(axis=2)
        remaining=raw-.30*upper[None,:,:]*proxy[:,:,None]
        signed=np.sign(remaining)*np.log2(1+np.abs(remaining))
        variants['subtract_'+half]=signed
        checks.append(dict(half=half,n=len(q),negative=(remaining<0).sum(),fraction_negative=(remaining<0).mean(),
              rho=pd.Series((tri[:,1]-tri[:,0]).mean(axis=1)).corr(
              pd.Series((signed[:,1]-signed[:,0]).mean(axis=1)),method='spearman')))
    return variants,pd.DataFrame(checks)


def extra(x,part,mode,tri,variants,public):
    selected=numbers(part['choose_k'])
    check=numbers(part['verify_k'])
    base=numbers(part['baseline_k_ids'])
    assert len(set(np.r_[selected,check,base]))==6
    d=x.copy()
    keep=np.ones(len(x),bool)
    controls=[]
    values=tri if mode not in variants else variants[mode]
    if mode.startswith('public'):
        keep=np.isfinite(public)
        if mode=='public_tri':
            d['preexisting']=public
            controls.append('preexisting')
    else:
        idx=np.arange(6) if mode.endswith('_all') or mode.startswith('subtract_') else base
        d['preexisting']=values[:,0,idx].mean(axis=1)
        controls.append('preexisting')
        if mode.startswith(('both','subtract_')):
            d['delta_tri']=(values[:,1,idx]-values[:,0,idx]).mean(axis=1)
            controls.append('delta_tri')
    for key in list(controls):
        d[key+'_sq']=d[key]**2
        controls.append(key+'_sq')
    probes=pd.DataFrame(dict(
        tri_base=tri[:,0,base].mean(axis=1),
        tri_delta=(tri[:,1,base]-tri[:,0,base]).mean(axis=1),
        tri_check_control=tri[:,0,check].mean(axis=1),
        tri_check_delta=(tri[:,1,check]-tri[:,0,check]).mean(axis=1),
        tri_mean_control=tri[:,0].mean(axis=1),
        tri_mean_change=(tri[:,1]-tri[:,0]).mean(axis=1)))
    if mode.startswith('public'):
        probes['p21']=public
    return d,keep,controls,probes


def fit(program,suite):
    d,m,k,follow=source(program)
    tri=k36matrix(d,'k36me3')
    order=crosswalk()
    assert tri.shape==k.shape
    variants={};public=None
    base='methyl_tri_'+program+'_'+suite+'_'
    if suite=='component':
        variants,q=corrected(d,tri,order)
        write(q,TAB/(base+'diagnostics.tsv'))
    if suite=='public':
        ref,_=public_profile()
        x=ref.set_index('landmark').reindex(d.landmark)
        public=x.H3K36me3_adj_P21.to_numpy()
        keep=np.isfinite(public)
        assert keep.sum()>.8*len(d)
        np.testing.assert_array_equal(x.center.to_numpy()[keep],d.center.to_numpy()[keep])
        print('Clean shared rounded P21 windows',keep.sum(),'of',len(d),flush=True)
    fields=specification(d,program)
    kinds=SUITES[suite]
    minimum=20. if program=='genes' else 40.
    allw={name:[] for name in kinds}
    support=[];failed=[];means=[]
    # Verify that processing the original four groups by this route gives the
    # same first matching fit before changing the conditioning variables.
    earlier=read(TAB/f'methyl_disjoint_{program}_balance.tsv')
    primary=read(TAB/f'methyl_disjoint_{program}_assignments.tsv.gz')
    for x,group,part in nominate(d,m,k,follow,program):
        if part['fold']==0:
            a=balance(x,group,fields,['selected_m','selected_m_sq'],['selected_k','selected_k_sq'],min_ess=minimum)
            prev=earlier[earlier['split'].eq(part['split'])&earlier.fold.eq(0)]
            np.testing.assert_allclose(a.status['minimum_ess'],prev.minimum_ess.item(),atol=1.e-7)
            previous=primary[primary['split'].eq(part['split'])&primary.fold.eq(0)].set_index('group').loc[ARM]
            for key in ['checked_m','checked_k','ub_d','ac_d']:
                np.testing.assert_allclose(a.weights.T@x[key],previous[key],atol=1.e-8)
        for kind in kinds:
            z,active,additional,probes=extra(x,part,kind,tri,variants,public)
            metadata=dict(kind=kind,**part)
            try:
                f=balance(z[active],group[active],fields+additional,
                          ['selected_m','selected_m_sq'],['selected_k','selected_k_sq'],min_ess=minimum)
            except NoSupport as err:
                failed.append(dict(**metadata,why=str(err)))
                continue
            w=np.zeros((len(d),4))
            w[active]=f.weights
            allw[kind].append(w)
            support.append(dict(**metadata,**f.status))
            values=pd.concat([x[['selected_m','selected_k','checked_m','checked_k','baseline_m','baseline_k',
                           'ub_d','ac_d','held_control_m','held_control_k']],probes,follow],axis=1)
            assert values.columns.is_unique and np.isfinite(values[active].to_numpy()).all()
            stats=f.weights.T@values[active].to_numpy()
            for j,arm in enumerate(ARM):
                means.append(dict(**metadata,arm=arm,n=(w[:,j]>0).sum(),effective=1./(w[:,j]@w[:,j]),
                             **dict(zip(values.columns,stats[j],strict=True))))
        if part['fold']==35:
            print(program,suite,part['split'],{name:len(a) for name,a in allw.items()},'unsupported',len(failed),flush=True)
    bad=pd.DataFrame(failed) if failed else pd.DataFrame(columns=['kind','split','fold','why'])
    write(bad,TAB/(base+'unsupported.tsv'))
    assert len(support)+len(failed)==len(kinds)*288
    if not support:
        print('No supported sensitivity',program,suite,flush=True)
        return
    diag=pd.DataFrame(support)
    out=pd.DataFrame(means)
    write(diag,TAB/(base+'checks.tsv.gz'))
    write(out,TAB/(base+'arms.tsv.gz'))
    wts=[]
    for kind,v in allw.items():
        if len(v)!=288:
            print('No full result for',kind,'supported',len(v),'of 288',flush=True)
            continue
        w=np.mean(v,axis=0)
        np.testing.assert_allclose(w.sum(axis=0),1.,atol=1.e-8)
        wts.append(pd.DataFrame(w,columns=ARM).assign(landmark=d.landmark,kind=kind))
    if wts:
        write(pd.concat(wts,ignore_index=True),TAB/(base+'weights.tsv.gz'))
    print(diag.groupby('kind')[['minimum_ess','max_smd']].agg({'minimum_ess':'min','max_smd':'max'}).to_string())
    print(out.groupby(['kind','arm'])[['effective','checked_m','checked_k','tri_check_control','tri_check_delta',
           'tri_mean_control','tri_mean_change','held_rna_broad']].mean().round(4).to_string())


def paired_change(d,exposures,libraries,kind,reference,draw):
    """Both comparisons use the same libraries and resampled chromosomes."""
    keynames=['K_average','M_average','high_both_minus_low_both','lowM_highK_minus_highM_lowK',
              'difference_of_differences']
    matrices=[exposures[k] for k in [kind,reference]]
    denominators=[draw(w) for w in matrices]
    assert min(a.min() for a in denominators)>0.
    responses={};lines=[]
    for endpoint,mode,scale,y,s in libraries:
        if mode=='unique':
            continue
        vals=[];boots=[]
        for w,size in zip(matrices,denominators,strict=True):
            v=w.T@y
            b=np.stack([draw(y*w[:,j,None])/size[:,j,None] for j in range(4)],axis=1)
            if scale=='ratio':
                assert min(v.min(),b.min())>0.
                v=np.log2(v);b=np.log2(b)
            vals.append(v);boots.append(b)
        for label in keynames:
            contrast=np.asarray(COMPARISONS[label])
            x=contrast@(vals[0]-vals[1])
            boot=np.einsum('k,rkj->rj',contrast,boots[0]-boots[1])
            r=summarize(x,boot,s)
            lines.append(dict(kind=kind,reference=reference,outcome=endpoint,scale=scale,contrast=label,**r[0]))
            if endpoint in ['early','adult']:
                responses[endpoint,scale,label]=r
    for (age,scale,label),r in responses.items():
        if age=='early':
            y=interaction(r,responses['adult',scale,label])
            lines.append(dict(kind=kind,reference=reference,outcome='adult_minus_early',scale=scale,contrast=label,**y))
    return lines


def assess(program,suite):
    prefix='methyl_tri_'+program+'_'+suite+'_'
    prev,weights,_,d,values,_=setup(program,load_panel())
    baseline=weights[weights.split.eq(-1)].reset_index(drop=True)
    assert baseline.landmark.equals(d.landmark) and baseline.used.eq(288).all()
    prior=read(TAB/(prev+'effects.tsv'))
    current=read(TAB/(prefix+'weights.tsv.gz'))
    draw=chromosome_draws(d.chrom.to_numpy())
    if suite=='component':
        full=read(TAB/('methyl_tri_'+program+'_library_weights.tsv.gz'))
        original=full[full.kind.eq('both_all')].reset_index(drop=True)
        assert original.landmark.equals(d.landmark)
        controls=[original.assign(kind='intact_A'),original.assign(kind='intact_B')]
        current=pd.concat([current,*controls],ignore_index=True)
    groups=[];libs=[];differences=[]
    arms={k:t[ARM].to_numpy() for k,t in current.groupby('kind')}
    arms['original']=baseline[ARM].to_numpy()
    for kind,x in current.groupby('kind'):
        assert x.landmark.tolist()==d.landmark.tolist()
        w=x[ARM].to_numpy()
        outcomes=values
        if suite=='component':
            outcome=OPPOSITE[kind[-1]]
            cols=HALVES[outcome]
            outcomes=[]
            for tag,mode,metric,y,s in values:
                if tag=='adult':
                    y=y[:,cols]
                    s=s.iloc[cols].reset_index(drop=True)
                outcomes.append((tag,mode,metric,y,s))
        records,measurements=readout(d,w,outcomes,dict(kind=kind),draw)
        groups.extend(records);libs.extend(measurements)
        reference_names=[]
        if suite=='library':
            reference_names=['original']
            if kind.startswith('both'):
                reference_names.append(kind.replace('both','control'))
        if suite=='public':
            reference_names=['original'] if kind=='public_subset' else ['public_subset']
        if suite=='component' and kind.startswith('subtract_'):
            reference_names=['intact_'+kind[-1]]
        for name in reference_names:
            if name not in arms:
                print('No supported reference for',kind,name,flush=True)
                continue
            if kind=='public_subset' and name=='original' and np.max(np.abs(w-arms[name]))<1.e-12:
                # Complete public coverage leaves exactly the original weights.
                # The change is identically zero. Fitting a residual-variance
                # model to numerical roundoff would imply spurious uncertainty.
                np.testing.assert_allclose(w,arms[name],atol=1.e-12,rtol=0)
                print('All public positions present. Same weights as original. Maximum difference',
                      np.max(np.abs(w-arms[name])),flush=True)
                continue
            differences.extend(paired_change(d,arms,outcomes,kind,name,draw))
        print('Readout',program,kind,len(records),flush=True)
    z=pd.DataFrame(groups)
    changes=pd.DataFrame(differences)
    check=pd.concat([z,prior.assign(kind='original')],ignore_index=True)
    check=check[~check['mode'].eq('unique')].set_index(['kind','outcome','scale','contrast'])
    assert check.index.is_unique
    for row in changes.itertuples(index=False):
        cols=(row.outcome,row.scale,row.contrast)
        expected=check.loc[(row.kind,*cols),'estimate']-check.loc[(row.reference,*cols),'estimate']
        np.testing.assert_allclose(row.estimate,expected,atol=1.e-8)
    if len(changes):
        write(changes,TAB/(prefix+'comparisons.tsv'))
    write(z,TAB/(prefix+'effects.tsv'))
    write(pd.concat(libs,ignore_index=True),TAB/(prefix+'samples.tsv.gz'))
    show=z.query("mode!='unique' and contrast in ['K_average','M_average'] and scale=='meanlog'")
    print(show.pivot(index=['kind','contrast'],columns='outcome',values='estimate').round(4).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('program',choices=['main','genes'])
    p.add_argument('suite',choices=SUITES)
    p.add_argument('action',choices=['fit','assess'])
    task=p.parse_args()
    (fit if task.action=='fit' else assess)(task.program,task.suite)

