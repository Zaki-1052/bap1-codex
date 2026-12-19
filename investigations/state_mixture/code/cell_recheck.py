# investigations/state_mixture/code/cell_recheck.py
"""Reconstruct the differentiating-age test after matching the underlying normal nuclei."""
from common import *
from age_direct import balance_direct,normal_result
from age import tails
from cell_design import DIFF
from panels import eligible
from weighting import derive,compare
from projection import measure
from model import Spec,HELDOUT
from paired_lp import solve,scenarios
from certify import reconstruct

MODES = ['equal','time','coarse','depth','time_depth']
FOCAL = ['P04diff','P07diff']
LAM = ['P14diff']


def fetch(x,anchor):
    p = readtab(OUT/'cell_profiles.tsv')
    path = K/'cell_profiles.f8'
    assert path.stat().st_size==8*NREF*len(p)
    print(path,sha(path),len(p))
    grid = np.memmap(path,mode='r',dtype='<f8',shape=(len(p),NREF))
    data = {}
    for sex in ['F','M']:
        cols = {}
        for z in p[p.Sex==sex].itertuples():
            name = z.level if z.rule=='equal' else z.level+'Q'+z.rule
            assert name not in cols
            cols[name]=grid[z.Index,x.order.to_numpy()]
        frame = pd.DataFrame(cols)
        assert set(STATES)<=set(frame) and (frame.to_numpy()>=0).all()
        np.testing.assert_allclose(frame[anchor].mean(0),1.,atol=1.e-9)
        data[sex] = frame
    return data


def variant(frame,mode):
    assert mode in MODES
    q = frame[STATES].copy()
    if mode!='equal':
        for group in DIFF:
            q[group] = frame[group+'Q'+mode]
    return q


def inspect_ages(x,raw,anchor,profiles,tech,controls):
    old = parquet(OUT/'age_direct_weights.parquet').set_index('fit_id')
    labels = readtab(OUT/'age_direct.tsv.gz')
    saved = labels.query("group=='P04P07diff' and region=='main' and rule=='main' and assay=='end' "
                         "and bulk_test=='all'").set_index('train')
    retained = []
    scores = []
    libraries = []
    all_ref = []
    w = []
    ids = np.flatnonzero(anchor)
    for train,test in [('F','M'),('M','F')]:
        old_id = saved.loc[train,'fit_id']
        base = old.loc[old_id]
        for mode in MODES:
            p,q = variant(profiles[train],mode),variant(profiles[test],mode)
            transfer,_ = normal_result(q,base.i,base.j,base.wi,base.wj,FOCAL,LAM)
            retained.append(dict(train=train,test=test,mode=mode,original=old_id,**transfer))
            early = p[FOCAL].to_numpy().mean(1)
            late = p[LAM].to_numpy().mean(1)
            left,right = tails(ids,(early+.25)/(late+.25))
            splits = [('none','all')]
            if mode in {'time','time_depth','equal'}:
                splits.extend([('March','July'),('July','March')])
            for previous,held in splits:
                wa,wb,fit = balance_direct(p,tech,controls.get(previous),left,right,FOCAL,LAM,True)
                key = 'nucleus_'+str(len(w)+1)
                info = dict(fit_id=key,train=train,test=test,mode=mode,old=previous,
                            bulk_test=held,n=len(left),**fit)
                for state,v in [('chosen',p),('heldout',q),('allcells',profiles[test][STATES])]:
                    eff,tsv = normal_result(v,left,right,wa,wb,FOCAL,LAM)
                    info.update({state+'_'+k:f for k,f in eff.items()})
                    all_ref.append(tsv.assign(fit_id=key,role=state))
                outcome,a,b = compare(x,raw,left,right,wa,wb,held)
                scores.append(dict(**info,**outcome))
                libraries.append(dict(fit_id=key,**dict(zip(NAMES,np.log2(a/b)))))
                w.append(dict(fit_id=key,i=left,j=right,wi=wa,wj=wb))
                for stage in DIFF:
                    u = profiles[test][[stage+'Qlow',stage+'Qhigh']].to_numpy()
                    ratio = np.log2((wa@u[left])/(wb@u[right]))
                    scores[-1][stage+'_low_minus_high'] = ratio[0]-ratio[1]
    retained = pd.DataFrame(retained)
    tab = pd.DataFrame(scores)
    print(retained[['train','test','mode','direct','early_shift','late_shift','span_other_gc']].round(3).to_string(index=False))
    print(tab[['fit_id','train','test','mode','bulk_test','ess_a','ess_b','chosen_direct','heldout_direct',
          'heldout_span_other_gc','P14diff_low_minus_high','effect','lo','hi','ctrl_mean']].round(3).to_string(index=False))
    write(retained,'cell_transfer.tsv')
    write(tab,'cell_reselection.tsv')
    write(pd.concat(all_ref,ignore_index=True),'cell_reselection_profiles.tsv.gz')
    write(pd.DataFrame(libraries),'cell_reselection_libraries.tsv')
    save(pd.DataFrame(w),OUT/'cell_reselection_weights.parquet')


def collect_relaxed(x,profiles,raw,anchor):
    y = raw/raw[anchor].mean(0)
    # Use the same, fixed normal marker lists as the first analysis, varying only their profiles.
    counts,reference = reconstruct(anchor,y,profiles)
    answers,certificates,history,span,details = [],[],[],[],[]
    for train in ['F','M']:
        test = HELDOUT[train]
        fit = Spec(train=train,reference=test)
        ref = reference[train]
        keys = ref.index.to_list()
        observed = np.stack([counts[train][k] for k in keys])
        for mode in ['equal','time','time_depth','expanded']:
            if mode=='expanded':
                keep = [s for s in ref.columns if s.endswith('Qlow') or s.endswith('Qhigh')]
                use = [*STATES,*keep]
            else:
                use = [s+'Q'+mode if mode!='equal' and s in DIFF else s for s in STATES]
            dec = ref[use].to_numpy()
            for origin in ['free','dominant']:
                pairs = dict(scenarios(fit))['all']
                tag = dict(train=train,test=test,mode=mode,origin=origin)
                result,dual,tbl,mix = solve(dec,observed,keys,pairs,use,origin,'simultaneous')
                answers.append(dict(**tag,**result))
                certificates.extend([{**tag,**a} for a in dual])
                history.append(tbl.assign(**tag))
                details.extend([{**tag,**r} for r in mix])
            # Use each reference sample separately. The supplied variants here can be noisier.
            ids = np.flatnonzero(x.clear)
            stats,_ = measure(x,ids,profiles[test][use].to_numpy(),y,mode,
                              dict(group='whole',train=train,test=test),False,False)
            span.append(stats)
    out = pd.DataFrame(answers)
    write(out,'cell_model.tsv')
    write(pd.DataFrame(certificates),'cell_model_proof.tsv.gz')
    write(pd.concat(history,ignore_index=True),'cell_model_ratios.tsv.gz')
    write(pd.DataFrame(details),'cell_model_outer.tsv.gz')
    write(pd.DataFrame(span),'cell_model_projection.tsv')
    print(out[['train','test','mode','origin','extra_lo','extra_hi']].round(3).to_string(index=False))


def run():
    x = positions()
    _,anchor = eligible(x,'main')
    raw = bulk_counts('end')
    profiles = fetch(x,anchor)
    _,_,tech,ctrl = derive({s:v[STATES] for s,v in profiles.items()},x,anchor,raw)
    inspect_ages(x,raw,anchor,profiles,tech,ctrl)
    collect_relaxed(x,profiles,raw,anchor)


if __name__=='__main__':
    run()
