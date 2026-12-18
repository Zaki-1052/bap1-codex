# investigations/variant/confirm.py
"""Validate within-element orientation with two independent chromatin runs after an independent baseline."""
from arms import *
from effects import BANDS,MAIN,MOD,TRACK,load,CHIP
from balance import build,weight,ANCHORS
from direction import RESAMPLE,RINDEX
from itertools import permutations
from scipy.stats import spearmanr
import gc

# The H2A.Z groups are observed sequencing runs. Acetylation and ubiquitin groups
# rely on agreement between published metadata and the numbered tracks. See the fingerprint checks.
GROUPS={'z':[(1,),(2,3),(4,5)],'ub':[(1,2),(3,4),(5,6)],'ac':[(1,),(2,3),(4,5)],
        'atac':[(1,4),(2,5),(3,6)]}
BAND_IDS=[0,2,3,4,5]

def observed(b,k,d):
    cols=CHIP[CHIP.mark.eq(k)].track.to_list()
    a=pd.concat([pd.read_parquet(STORE/(c+'.parquet'),columns=['side','id',*cols],use_threads=False,
             filters=[('reference','=','lineage'),('band','=',b)]) for c in AUTO])
    units=[]
    for side in ['L','R']:
        f=a[a.side==side].set_index('id')
        assert f.index.is_unique
        units.append(f.loc[d.id,cols].to_numpy(float))
    data=np.stack(units,axis=1)
    return data,cols,.25

def counted(b,k,d):
    sources=read(RESULT/'arm_sources.tsv')
    s=sources[sources.mark.eq(k)].sort_values('track')
    assert s.name.is_unique and len(s)==(10 if k=='z' else 12)
    mats=[]
    width=BANDS[b][1]-BANDS[b][0]+1
    for r in s.itertuples():
        z=pd.read_parquet(ROOTOUT/(r.track+'.parquet'),filters=[('band','=',b)],use_threads=False)
        assert z.id.is_unique and np.array_equal(z.id,d.id)
        mats.append(z[['u_left','u_right']].to_numpy(float)/r.unique*(1.e7*1000/width))
    return np.stack(mats,axis=2),s.track.to_list(),1.

def signals(data,k):
    matrix,names,prior=data
    assert np.isfinite(matrix).all()
    q=CHIP.set_index('track').loc[names]
    assert q.mark.eq(k).all()
    ctx=[]
    for j,ids in enumerate(GROUPS[k]):
        u=q.replicate.isin(ids)
        assert (u&q.condition.eq('mut')).sum()==(u&q.condition.eq('ctrl')).sum()==len(ids)
        control=matrix[:,:,u&q.condition.eq('ctrl')].mean(axis=2)
        mutant=matrix[:,:,u&q.condition.eq('mut')].mean(axis=2)
        a=np.log2(control+prior);z=np.log2(mutant+prior)
        # The same chromosome right-minus-left convention is used in both genotypes.
        ctx.append(dict(ctrl=a[:,1]-a[:,0],ctrlmean=a.mean(axis=1),
                        diff=(z[:,1]-z[:,0])-(a[:,1]-a[:,0])))
    return ctx

def summarize(a,d,sg,b,k,assay,orienter,baseline,test,dx,source,mask):
    raw=a[orienter]['diff']
    idx=np.flatnonzero(mask)
    r=d.iloc[idx].copy()
    sign=sg[idx]
    hold=a[test]['diff'][idx]
    # Withhold all components of the third run from training and balance for the focal mark.
    # Control means for other marks come from their first registered split per the main study.
    for name in ['ctrl','ctrlmean']:
        r[k+'_A'+name]=a[baseline][name][idx].astype('f4')
    dna_test={'A':'B','B':'A'}[dx]
    x=build(r,'A',dx,[j for j in ANCHORS if j!=k] if source=='changes' else [])
    w,bal=weight(raw[idx],sign,x)
    ess=1/(w@w)
    supported=ess>=500 and ess>=.02*len(w) and bal.weighted.abs().max()<.005 and abs(w@sign)<1.e-4
    base=dict(mark=k,format=assay,band=b,training=orienter,baseline=baseline,held=test,adjust=source,
              dna_test=dna_test,n=len(w),ess=ess,max_imbalance=bal.weighted.abs().max(),supported=supported)
    if not supported:
        print('omit',base,flush=True)
        return [dict(**base,outcome=name) for name in MOD+['held_signal']]
    c=r.chrom.map(RINDEX).to_numpy()
    denom=RESAMPLE@np.bincount(c,weights=w,minlength=19)
    assert denom.min()>0
    output=[]
    tags=MOD+['held_signal']
    held_data=np.column_stack([r[[j+'_'+dna_test for j in MOD]].to_numpy(float),hold])
    oriented=sign[:,None]*held_data
    score=np.column_stack([np.bincount(c,weights=v*w,minlength=19) for v in oriented.T])
    lower,upper=np.quantile((RESAMPLE@score)/denom[:,None],[.025,.975],axis=0)
    assert np.isclose((w@oriented)[:2].sum(),(w@oriented)[2],atol=.0001)
    for j,tag in enumerate(tags):
        z=oriented[:,j]
        row=dict(**base,outcome=tag,training_mean=w@abs(raw[idx]),raw_mean=z.mean(),
                 observed=w@z,chr025=lower[j],chr975=upper[j],positive=w@(z>1.e-5),negative=w@(z< -1.e-5))
        if tag in MOD:
            batch=0 if dna_test=='A' else 1
            for ix in [batch,batch+2]:
                for gt,offset in [('ctrl',0),('mut',4)]:
                    row[gt+str(ix)]=(w*sign)@r[f'{tag}_y{ix+offset}']
        output.append(row)
    return output

def run(mark,method,chosen):
    label=mark+'_'+method
    rows=[]
    for b in chosen:
        d=load('lineage',b)
        data=(counted if method=='raw' else observed)(b,mark,d)
        a=signals(data,mark)
        eligible=[]
        for i in range(3):
            v=abs(a[i]['diff'])
            eligible.append((v>=np.quantile(v,.8))&(v>1.e-7))
        for train,baseline,test in permutations(range(3)):
            for source in ['controls','changes']:
                for dx in ['A','B']:
                    z=summarize(a,d,np.sign(a[train]['diff']),b,mark,method,train,baseline,test,dx,source,eligible[train])
                    rows.extend(z)
        one=pd.DataFrame(rows).query('band==@b')
        print(label,b,'unsupported',int((~one.supported).sum()),flush=True)
        print(one.pivot_table(index='adjust',columns='outcome',values='observed').round(4).to_string(),flush=True)
        del data,d,a
        gc.collect()
    return pd.DataFrame(rows)
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--mark',choices=list(GROUPS),nargs='+',required=True)
    p.add_argument('--pilot',action='store_true')
    args=p.parse_args()
    for mark in args.mark:
        method='raw' if mark in ['z','atac'] else 'tracks'
        res=run(mark,method,[2] if args.pilot else BAND_IDS)
        write(res,RESULT/(mark+'_held'+('_pilot' if args.pilot else '')+'.tsv.gz'))

