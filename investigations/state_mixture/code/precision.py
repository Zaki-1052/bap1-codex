# investigations/state_mixture/code/precision.py
"""A support-matched reassignment diagnostic for changes after cell-level weighting."""
from scipy.sparse import csc_matrix
from time import monotonic
from common import *
from panels import eligible
from weighting import derive
from cell_recheck import fetch
from cell_design import DIFF
from age_direct import balance_direct,normal_result
from age import tails
from effects import stat

N = 99
SEED = 831904
STYLES = ['time','time_depth']
EARLY = ['P04diff','P07diff']
LATE = ['P14diff']


def inputs():
    data = readtab(OUT/'cell_contributions.tsv.gz')
    count = readtab(OUT/'anchor_counts.tsv')
    np.testing.assert_array_equal(data.column,count.column)
    data['anchor_count']=count.anchor_count
    d = data[data.state.isin(DIFF)].reset_index(drop=True)
    row = np.fromfile(K/'diff_row.i4',dtype='<i4')
    val = np.fromfile(K/'diff_values.u1',dtype='u1')
    ptr = np.fromfile(K/'diff_indptr.i4',dtype='<i4')
    assert ptr[0]==0 and ptr[-1]==len(val)==len(row) and len(ptr)==len(d)+1
    matrix = csc_matrix((val,row,ptr),shape=(50091,len(d)))
    assert matrix.has_canonical_format and val.min()>=1 and val.max()<=5
    np.testing.assert_array_equal(matrix.sum(0).A1,d.anchor_count)
    return d,matrix


def reassign(d,matrix,ref):
    rng = np.random.default_rng(SEED)
    profiles = {}
    qc = []
    for key,u in d.groupby('key_id',sort=True):
        sex = u.Sex.iloc[0]
        state = u.state.iloc[0]
        measured = u[['w_time','w_time_depth']].to_numpy(float)
        groups = pd.DataFrame(dict(
          depth=pd.qcut(u.nFrags,10,labels=False),
          tss=pd.qcut(u.TSSEnrichment,3,labels=False))).groupby(['depth','tss']).indices
        shuffled = np.empty((len(u),2,N+1))
        shuffled[:,:,0]=measured
        for j in range(1,N+1):
            for b in groups.values():
                shuffled[b,:,j] = measured[rng.permutation(b)]
        np.testing.assert_allclose(shuffled.sum(0),1.,atol=1.e-10)
        for idx in groups.values():
            np.testing.assert_allclose(np.sort(shuffled[idx],axis=0),
                 np.broadcast_to(np.sort(measured[idx],axis=0)[:,:,None],(len(idx),2,N+1)),atol=1.e-12)
        for i,rule in enumerate(STYLES):
            use = shuffled[:,i]
            mu = (matrix[:,u.index]@(use/u.anchor_count.to_numpy()[:,None]))*matrix.shape[0]
            np.testing.assert_allclose(mu[:,0],ref[sex][state+'Q'+rule],atol=1.e-9,rtol=1.e-9)
            np.testing.assert_allclose(mu.mean(0),1.,atol=1.e-9)
            profiles[sex,state,rule] = mu
            qc.append(pd.DataFrame(dict(key_id=key,sex=sex,state=state,rule=rule,trial=np.arange(N+1),
                        time=u.Pseudotime_GC.to_numpy()@use,depth=u.nFrags.to_numpy()@use,
                        tss=u.TSSEnrichment.to_numpy()@use,
                        anchor=u.anchor_count.to_numpy()@use,ess=1./np.sum(use**2,axis=0))))
    return profiles,pd.concat(qc)


def run():
    tic = monotonic()
    x = positions()
    _,anchor = eligible(x,'main')
    raw = bulk_counts('end')
    ref = fetch(x,anchor)
    _,_,tech,_ = derive({s:v[STATES] for s,v in ref.items()},x,anchor,raw)
    tech = tech[anchor].reset_index(drop=True)
    narrow = {s:v[anchor].reset_index(drop=True) for s,v in ref.items()}
    data,mat = inputs()
    q,qc = reassign(data,mat,narrow)
    write(qc,'reassigned_cells.tsv.gz')
    outcome = raw[anchor]
    idx = np.arange(len(outcome))
    existing = readtab(OUT/'cell_reselection.tsv').query("bulk_test=='all'")
    results=[]
    estimates=[]
    for train,test in [('F','M'),('M','F')]:
        for rule in STYLES:
            initial = existing[existing.train.eq(train)&existing['mode'].eq(rule)].iloc[0]
            ys = []
            ref_separation = []
            for trial in range(N+1):
                frames = {}
                for sex in [train,test]:
                    v = narrow[sex][STATES].copy()
                    for name in DIFF:
                        v[name] = q[sex,name,rule][:,trial]
                    frames[sex]=v
                p = frames[train]
                left,right = tails(idx,(p[EARLY].mean(1).to_numpy()+.25)/(p[LATE].mean(1).to_numpy()+.25))
                wa,wb,support = balance_direct(p,tech,None,left,right,EARLY,LATE,True)
                f,_ = normal_result(frames[test],left,right,wa,wb,EARLY,LATE)
                score = np.log2((wa@outcome[left])/(wb@outcome[right]))
                ys.append(score)
                ref_separation.append(f['direct'])
                d = stat(score,exact=False)
                if trial==0:
                    np.testing.assert_allclose(d['effect'],initial.effect,atol=1.e-7)
                    np.testing.assert_allclose(f['direct'],initial.heldout_direct,atol=1.e-7)
                results.append(dict(train=train,test=test,rule=rule,trial=trial,**f,**support,
                             **d,**dict(zip(NAMES,score))))
                if trial%20==0:
                    print(train,rule,trial,'seconds',round(monotonic()-tic,1),flush=True)
            y = np.stack(ys)
            observed = stat(y,exact=False)['effect']
            separation = np.array(ref_separation)
            dif = stat(y[0]-y[1:].mean(0))
            row = dict(train=train,test=test,rule=rule,n=N,actual=observed[0],
                       avg=observed[1:].mean(),p025=np.quantile(observed[1:],.025),p975=np.quantile(observed[1:],.975),
                       below=int((observed[1:]<=observed[0]).sum()),direct=separation[0],
                       avg_direct=separation[1:].mean(),below_direct=int((separation[1:]<=separation[0]).sum()),
                       **dif)
            estimates.append(row)
    write(pd.DataFrame(results),'reassigned_tests.tsv.gz')
    summary = pd.DataFrame(estimates)
    write(summary,'reassigned_summary.tsv')
    print(summary.round(4).to_string(index=False))


if __name__=='__main__':
    run()
