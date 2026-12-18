# investigations/kinetics/groups.py
"""Precompute disjoint-pool composition measurements for endpoint counterexamples."""
from common import *
from itertools import product
from time import monotonic
import sys
BASE=Path(__file__).resolve().parent
OUTPUT=BASE/'results'
sys.path.insert(0,str(BASE.parent/'acquisition'))
from trajectory import age_indices,load,FOLDS,KEYS,METRICS,BIO
from reach import locations,mark_increase
from flows import MODES

# This small table is the per-library transfer from the lab's control molecules.
RATES=R/'investigations/progression/results/calibration_rates.tsv'
MAPPING=read(RATES)
assert MAPPING.sample_id.tolist()==BIO.sample_id.tolist()


def masks(z,e,a):
    ids,_=age_indices(e,a)
    def get(k):
        h=z[[f'{k}{i}' for i in ids]].to_numpy(float)
        return (h[:,2]+h[:,3]-h[:,0]-h[:,1])/2
    y=get('total')
    h=get('hmc')
    k4=mark_increase(z,'k4')
    ring=mark_increase(z,'ring')
    ac=mark_increase(z,'ac')
    ac_loss=(z.ac_d.values<-.5)&(z.ac_pool.values>=10)
    atac=mark_increase(z,'atac')
    atac_loss=(z.atac_d.values<-.5)&(z.atac_pool.values>=10)
    for direction,sign in [('gain',1),('loss',-1)]:
        d=y*sign
        for cut in range(10,41,5):
            yield direction,'at_least_'+str(cut),d>=cut
            yield direction,'band_'+str(cut),(d>=cut)&(d<(cut+5 if cut<40 else 101))
        s=d>=20
        for name,hit in {'ac_up':ac,'ac_down':ac_loss,'ac_middle':~ac&~ac_loss,'atac_up':atac,'atac_down':atac_loss,
              'k4_and_ring':k4&ring,'k4_without_ring':k4&~ring,'ring_without_k4':ring&~k4,'neither':~ring&~k4,
              'k4_atac':k4&atac,'atac_call_up':z.atac_gain,'atac_call_down':z.atac_loss,'ub_call_up':z.ub_gain,
              'ring_call_up':z.ring_gain,'no_ub_ring':~z.ub_tested&~z.ring_tested,'distal':z.distal,
              'h_up':h>=5,'h_down':h<=-5,'h_stable':abs(h)<5,
              'h_increase':h>0,'h_decrease':h<=0,'n10':z.n>=10,'n5_all':z.n5==z.n,
              'no_mask':(z.visible==500)&(z.masked_cg==0)}.items():
            yield direction,name,s&np.asarray(hit)
        for k in range(0,100,10):
            base=z[[f'total{j}' for j in ids[2:]]].mean(axis=1).to_numpy()
            yield direction,'adult_'+str(k),s&(base>=k)&(base<k+10)
    # No age selection. These are broad windows intersecting full DiffBind calls.
    for name,flag in [('atac_gain',z.atac_gain),('atac_loss',z.atac_loss),('ub_gain',z.ub_gain),
                      ('ring_gain',z.ring_gain)]:
        yield 'by_mean',name,flag.to_numpy()


def transitions():
    p=MAPPING.copy()
    adult=p.stage.eq('adult')
    for k in ['M','H']:
        p.loc[adult,'U_to_'+k]=p.loc[adult,'Ufiltered_to_'+k]
    for give in [False,True]:
        p['H_to_M']=1.-p.H_to_H if give else 0.
        t=p[[a+'_to_'+b for a in ['M','H','U'] for b in ['M','H']]].to_numpy().reshape(16,3,2)
        conv=np.concatenate([t,1-t.sum(axis=2,keepdims=True)],axis=2)
        assert np.all(np.linalg.cond(conv)<1.2)
        yield 'error_missing_to_m' if give else 'error_control',conv


def collect():
    rows=[];checks=[]
    for c in AUTO:
        begin=monotonic()
        x=locations(c,include_cov=True)
        # Read both actual sums and individual typed fractions. Coverage applies to the exact dyad panel.
        m=x[KEYS].to_numpy(float).reshape(len(x),16,3)
        unknown=m[:,:,2]-m[:,:,0]-m[:,:,1]
        assert np.min(unknown)>-2e-5 and np.isfinite(m).all()
        cov=x[[f'cov{i}' for i in range(16)]].to_numpy(float)
        cv=cov/x.n.values[:,None]
        assert cv.min()>=1
        for e,a in FOLDS:
            _,held=age_indices(e,a)
            for group,selection,loc in masks(x,e,a):
                idx=np.flatnonzero(loc)
                if not len(idx):continue
                n=x.n.values[idx]
                start=x.start.values[idx]
                # Sum first over windows. Label each sex and batch separately in the output.
                snap=m[idx].sum(axis=0)
                u=unknown[idx].sum(0)
                coverage=cv[idx].sum(0)
                header=dict(chrom=c,early=e,late=a,direction=group,selection=selection,n=len(idx),
                            dyads=int(n.sum()),blocks=int((np.diff(start)>500).sum()+1))
                for k in held.ravel():
                    rows.append(dict(**header,offset=k,mc=snap[k,0],hmc=snap[k,1],total=snap[k,2],
                                unresolved=u[k],mean_depth=coverage[k]))
            # Preserve exact selection membership independent of subsequent modelling
            # for the two main panels. Group assignment remains fixed on unweighted screening DNA.
            cross=x[[f'total{j}' for j in age_indices(e,a)[0]]].to_numpy(float)
            delta=(cross[:,2]+cross[:,3]-cross[:,0]-cross[:,1])/2
            for direction,flag in [('loss',delta<=-20),('gain',delta>=20)]:
                hit=np.flatnonzero(flag)
                checks.append(dict(chrom=c,early=e,late=a,direction=direction,n=len(hit),
                    dtype='indices',sha256=hashlib.sha256(x.start.values[hit].astype('<i8').tobytes()).hexdigest()))
        print(c,len(rows),'seconds',round(monotonic()-begin,1),flush=True)
    out=pd.DataFrame(rows)
    write(out,OUTPUT/'composition_chrom.tsv.gz',float_format='%.13g')
    write(pd.DataFrame(checks),OUTPUT/'selection_checks.tsv')
    return out


def verify(z):
    # Rebuild the numbers published in the earlier reach table from the separate counts here.
    expected=read(BASE.parent/'acquisition/results/reach_splits.tsv.gz')
    fields=['direction','early','late','offset']
    sample=z[z.selection.eq('at_least_20')].groupby(fields,as_index=False)[
        ['n','total','mc','hmc','unresolved','mean_depth']].sum()
    for k in ['mc','hmc','total','unresolved','mean_depth']:sample[k]/=sample.n
    sample['id']=BIO.sample_id.to_numpy()[sample.offset]
    for (direction,e,a),q in sample.groupby(fields[:3]):
        ref=expected.query("model=='main' and signal=='all' and early==@e and late==@a")
        ref=ref[ref.group==direction+'20'].iloc[0]
        assert (q.n==ref.n).all()
        _,held=age_indices(e,a)
        v=q.set_index('offset').loc[held.ravel(),['mc','hmc','total']].to_numpy().reshape(4,2,3).mean(1)
        np.testing.assert_allclose(v[3]-v[2],ref[['mc_adult','hmc_adult','total_adult']].to_numpy(float),atol=1.e-6)
        np.testing.assert_allclose(v[2,2]-v[0,2],ref.total_normal,atol=1.e-6)
    write(sample,OUTPUT/'composition_pools.tsv',float_format='%.12g')
    print('windows and effects reproduced',len(sample),flush=True)


if __name__=='__main__':verify(collect())
