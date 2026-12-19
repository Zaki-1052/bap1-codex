# investigations/nanopore/phenotype.py
"""Observed strand alignment versus a local Bap1 departure from the 500 bp mean.

Only screening pools supply evoC predictors. The matched suffix/batch not used for
screening supplies age contrasts and both genotype contrasts, retaining both sexes.
"""
import argparse
from itertools import combinations_with_replacement
from time import monotonic
import scipy.linalg as sla
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from data import np,pd,TAB,write,read,profiles,LABELS,AUTO
from design import measurements,predictor
from regions import SPLITS,held,source
import tails

SEQ=['A','B','TM','D1','gc','extra_cg','abs_dA','abs_dTM','dA_x_dTM']
STATES=['young_T','young_H','adult_T','adult_H','ont_T','ont_H']
SQUARE=[(i,j) for i,j in combinations_with_replacement(range(6),2)]
QUAD=[STATES[i]+'*'+STATES[j] for i,j in SQUARE]
QUALITY=['lab_y_logdepth','lab_a_logdepth']+[s+k for s in ['avg_','A_','TET_'] for k in ['fail','nocall','diff','del','logdepth']]
POLARITY=['A_align','TET_align','TET_H']
NEGATIVE=['shift_A','shift_TET']
SCORES=POLARITY+NEGATIVE
MOUSE=[feature+suffix for suffix in ['2','3'] for feature in POLARITY+['T','H']]
TERMS=SEQ+STATES+QUAD+QUALITY+SCORES+MOUSE
FAMILIES=['total','H','M']
ENDPOINT=['normal','adult','P12','interaction','P12_ctrl','adult_ctrl','adult_mut']
OUTCOME=[f'{k}_{e}_{sample}' for k in FAMILIES for e in ENDPOINT for sample in ['F','M']]
ALL=TERMS+OUTCOME
assert len(set(ALL))==len(ALL)
SETS=['gain','loss','gain_both','gain_neither','gain_ac_loss','gain_ac','loss_ac','loss_ac_loss']
SPECS=['primary','strict']


def centered(a,g):
    """Remove a fixed intercept per tile. Return transformed values and within-tile weights."""
    starts=np.r_[0,np.flatnonzero(g[1:]!=g[:-1])+1]
    n=np.diff(np.r_[starts,len(a)])
    assert np.all(g[1:]>=g[:-1]) and min(n)>=2
    avg=np.add.reduceat(a,starts,axis=0)/n[:,None]
    return a-np.repeat(avg,n,axis=0),np.repeat(1./n,n),n


def exact_adjust(a,g,word):
    """Frisch-Waugh-Lovell residual crossproducts after tile and complete 8-mer fixed effects.

    With equal weights per tile, V[t,k] is the fraction of sites in tile t with word k.
    Demeaning the one-hot word matrix within tile gives Gram diag(V'1) - V'V.
    Its null space is constant within each connected component of word co-occurrence.
    """
    z,w,n=centered(a,g)
    labels,k=np.unique(word,return_inverse=True)
    cols=len(labels)
    rows=np.repeat(np.arange(len(n)),n)
    v=csr_matrix((w,(rows,k)),shape=(len(n),cols))
    freq=np.asarray(v.sum(axis=0)).ravel()
    adjacency=v.T@v
    components,comp=connected_components(adjacency,directed=False)
    drop=pd.Series(freq).groupby(comp).idxmax().to_numpy()
    assert len(drop)==components
    free=np.ones(cols,bool)
    free[drop]=False
    # The conditional moment is invariant to the choice of one reference word in each component.
    gram=np.diag(freq)-adjacency.toarray()
    rhs=np.column_stack([np.bincount(k,weights=w*y,minlength=cols) for y in z.T])
    coef=np.zeros((cols,z.shape[1]))
    coef[free]=sla.solve(gram[free][:,free],rhs[free],assume_a='pos')
    err=np.abs(gram@coef-rhs).max()
    assert err<1.e-6,(err,cols,components)
    result=(z.T*w)@z-rhs.T@coef
    assert np.max(np.abs(result-result.T))<1.e-5
    return (result+result.T)/2,dict(words=cols,components=components,df_word=cols-components,orthogonality=err)


def score_external(d,idx,profile):
    # Scale by the RMS strand difference in the biochemical table, independent of all genomic data.
    code=d['words'][idx]
    xp=predictor(profile,np.arange(4096),'strand')[:,[0,2]]
    scale=np.sqrt(np.mean(xp*xp,axis=0))
    orient=xp/scale
    orient[:,1]*=-1
    align=orient[code]
    shifted=orient[d['shift'][idx]]
    scores=profile[2][0,code][:,[LABELS.index(k) for k in SEQ[:6]]]
    seq=np.column_stack([scores,np.abs(align),align[:,0]*align[:,1]])
    raw=d['mouse'][idx]
    mouse_data=[]
    measurements_all=[]
    for j in range(2):
        r=measurements(raw[:,j])
        delta=r[:,0]-r[:,1]
        avg=r.mean(axis=1)
        # A unit in the following predictors is ten percentage points of oriented T or H
        # difference at a dyad with one RMS orientation contrast.
        p=np.column_stack([10.*delta[:,0,None]*align,-10.*delta[:,2]*align[:,1],avg[:,0],avg[:,2]])
        mouse_data.append(p)
        measurements_all.append(r)
    a,b=mouse_data
    pooled=(a+b)/2.
    y=(measurements_all[0]+measurements_all[1])/2
    delta=y[:,0]-y[:,1]
    negative=10.*delta[:,0,None]*shifted
    quality=y[:,:,[5,6,7,8,4]].copy()
    quality[:,:,:4]*=10.
    quality[:,:,4]=np.log(quality[:,:,4])
    dq=quality[:,0]-quality[:,1]
    q=np.column_stack([quality.mean(1),dq*align[:,0,None],dq*align[:,1,None]])
    return seq,pooled[:,3:5],q,np.column_stack([pooled[:,:3],negative,a,b])


def score_lab(d,idx,key):
    # No discovery pool contributes to these laboratory endpoints.
    screen,test=source.age_indices(*map(int,key))
    np.testing.assert_array_equal(test,held(key))
    assert set(screen).isdisjoint(test.ravel()) and set(screen+4).isdisjoint(test.ravel())
    raw=d['lab'][idx].astype('i4')
    depth=raw[:,:,2]+raw[:,:,3]
    assert np.min(depth)>0 and np.all(raw[:,:,:2].sum(2)<=raw[:,:,2])
    m=raw[:,:,[2,1,0]]/depth[:,:,None]
    s=m[:,screen,:2].reshape(len(raw),2,2,2).mean(axis=2)
    states=s.reshape(len(raw),-1)
    d0=np.log(depth[:,screen].reshape(len(raw),2,2).mean(2))
    z=m[:,test,:]
    assert z.shape[1:]==(4,2,3)
    py,my,pa,ma=z.transpose(1,0,2,3)
    # Sample order is female then male in every cohort and assignment.
    y=np.stack([pa-py,ma-pa,my-py,(ma-pa)-(my-py),py,pa,ma],axis=1).transpose(0,3,1,2)
    return states,d0,100*y.reshape(len(raw),-1)


def matrix(d,idx,key,ext):
    seq,ont,q,exposure=ext
    lab,depth,y=score_lab(d,idx,key)
    states=np.column_stack([lab,ont])
    scaled=states*np.array([2.,4.,2.,4.,2.,4.])-np.array([1.,.5,1.,.5,1.,.5])
    sq=np.column_stack([scaled[:,i]*scaled[:,j] for i,j in SQUARE])
    mat=np.column_stack([seq,scaled,sq,depth,q,exposure,y])
    assert mat.shape==(len(idx),len(ALL)) and np.isfinite(mat).all()
    return mat


def strict_mask(d,profile):
    ct=d['mouse']
    valid=ct[:,:,:,:3].sum(axis=3)
    frac=ct[:,:,:,4]/(ct[:,:,:,4]+valid)
    # A more restricted comparison. Its biological background also differs.
    ok=(d['raw'][:,:,:,:3].sum(3).min(axis=(1,2))>=8)&(frac.max(axis=(1,2))<=.15)
    ok&=profile[2][0,d['words'],-1]<0
    ok&=~profile[3][d['words']]
    return ok


def reduced(idx,regions):
    group=regions[idx]
    local=np.zeros(len(idx),bool)
    k=np.flatnonzero(np.diff(group)==0)
    local[k]=True
    local[k+1]=True
    return idx[local]


def collect():
    d=tails.get()
    prof=profiles()
    strict=strict_mask(d,prof)
    stats=[]
    rows=[]
    for i,c in enumerate(AUTO,1):
        t=monotonic()
        idx=np.flatnonzero(d['chrom']==i)
        x=score_external(d,idx,prof)
        for key in SPLITS:
            mat=matrix(d,idx,key,x)
            for version in SPECS:
                for name in SETS:
                    subset=d['groups'][name,key][idx]
                    if version=='strict':subset=subset&strict[idx]
                    use=reduced(np.flatnonzero(subset),d['region'][idx])
                    if not len(use):continue
                    z,w,n=centered(mat[use],d['region'][idx[use]])
                    gram=(z.T*w)@z
                    assert np.min(np.diag(gram))>=0
                    stats.append((gram+gram.T)/2)
                    rows.append(dict(chrom=c,split=key,group=name,version=version,tiles=len(n),dyads=len(use)))
        print(c,len(rows),round(monotonic()-t,1),'s',flush=True)
    save('phenotype',stats,rows,ALL)


def save(prefix,stats,rows,fields):
    out=TAB/(prefix+'_moments.npz')
    # Symmetry halves the on-disk matrix volume.
    packed=np.stack(stats)[:,*np.triu_indices(len(fields))]
    np.savez_compressed(out,values=packed,fields=fields)
    write(pd.DataFrame(rows),TAB/(prefix+'_index.tsv'))
    with np.load(out) as f:
        np.testing.assert_array_equal(packed,f['values'])
        assert list(f['fields'])==fields
    print(prefix,out.stat().st_size)


def exact():
    """Exact oriented 8-mer partial slopes for the full sample only, evaluated separately per screen."""
    d=tails.get()
    prof=profiles()
    rows=[]
    stats=[]
    fields=ALL[len(SEQ):]
    for key in SPLITS:
        for name in SETS:
            t=monotonic()
            idx=np.flatnonzero(d['groups'][name,key])
            ext=score_external(d,idx,prof)
            mat=matrix(d,idx,key,ext)[:,len(SEQ):]
            g=d['region'][idx]
            residual,info=exact_adjust(mat,g,d['words'][idx])
            rows.append(dict(split=key,group=name,tiles=len(np.unique(g)),dyads=len(g),**info))
            stats.append(residual)
            print(name,key,info,round(monotonic()-t,1),flush=True)
            del mat,ext
    save('exact_words',stats,rows,fields)


def validate():
    """Compare the projection to a dense least-squares model on actual dyads from a small group."""
    import statsmodels.api as sm
    d=tails.get()
    prof=profiles()
    idx=np.flatnonzero(d['groups']['gain','11'])
    # Require repeated 8-mers in multiple tiles to leave residual information after both fixed effects.
    common=np.argsort(np.bincount(d['words'][idx]))[-96:]
    use=np.flatnonzero(np.isin(d['words'][idx],common))
    use=reduced(use,d['region'][idx])[:480]
    idx=idx[reduced(use,d['region'][idx])]
    g=d['region'][idx]
    y=matrix(d,idx,'11',score_external(d,idx,prof))
    # Verify held-out control and genotype offsets by an independent explicit mean.
    pooled=d['lab'][idx].astype('f8')
    v=pooled[:,:,2]/(pooled[:,:,2]+pooled[:,:,3])
    np.testing.assert_allclose(y[:,ALL.index('total_adult_F')],100.*(v[:,13]-v[:,9]))
    np.testing.assert_allclose(y[:,ALL.index('total_P12_M')],100.*(v[:,7]-v[:,3]))
    np.testing.assert_allclose(y[:,ALL.index('total_normal_M')],100.*(v[:,11]-v[:,3]))
    terms=['A_align','TET_align','adult_H','total_adult_F','H_adult_M','total_normal_F']
    sample=y[:,[ALL.index(k) for k in terms]]
    for code in [d['words'][idx],(d['words'][idx]//16)%16]:
        result,diagnostic=exact_adjust(sample,g,code)
        design=np.column_stack([pd.get_dummies(g,dtype=float),pd.get_dummies(code,dtype=float)])
        _,w,n=centered(sample,g)
        # Select a full-rank set independently by pivoted QR. Only the fitted subspace matters.
        _,r,piv=sla.qr(design,pivoting=True,mode='economic')
        rank=int((np.abs(np.diag(r))>1.e-9).sum())
        assert rank==len(n)+diagnostic['df_word'] and rank<len(g)-50
        reduced_design=design[:,piv[:rank]]
        residual=np.column_stack([sm.WLS(col,reduced_design,weights=w).fit().resid for col in sample.T])
        expected=(residual.T*w)@residual
        np.testing.assert_allclose(result,expected,atol=1.e-8,rtol=1.e-8)
        print(len(g),len(n),diagnostic,'maximum crossproduct gap',np.max(np.abs(result-expected)))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['collect','exact','validate'])
    arg=parser.parse_args().mode
    {'collect':collect,'exact':exact,'validate':validate}[arg]()
