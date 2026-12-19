# investigations/sequence/decompose.py
"""How much of the within-window 5hmCG slope tracks total modified CG?

Compute both an exact arithmetic breakdown and an opportunity-weighted
version using two distinct samples per age/condition. No T or H imputations.
"""
from argparse import ArgumentParser
import published
from populations import *
from slopes import MODELS, LABELS, demean

FEATURES=['A','B','TM','D1','gc','extra_cg','E1']
GROUPS=['stable','loss','gain','gain_both','gain_neither','loss_ac_loss','gain_ac_loss',
        'loss_ac','gain_ac','loss_both']
LAB=['P12_ctrl','P12_mut','adult_ctrl','adult_mut']
OUTSIDE=['He7','He79']
BANDS=list(range(0,100,10))
KEY=['series','group','split','chrom']
P=len(FEATURES)
SCORES=['T','H','amount','remainder','cross_T','cross_H','cross_amount','cross_remainder']
NPACK=P*(P+1)//2
TRI=np.triu_indices(P)
HOME=KEEP/'decompose'
BASE=Path(__file__).parent


def groups(c,x,masks,e,a):
    key=str(e)+str(a)
    arg=read(tiles.TAB/'annotation_qc.tsv').query('chrom==@c')
    z=tiles.KEEP/'tiles'/(c+'_annotations.parquet')
    assert hash_file(z)==arg.sha256.dropna().item()
    v=pd.read_parquet(z,columns=['chrom','start','any_tss','island','island_unmasked'],use_threads=False)
    # Identical BED starts stored at 32 and 64 bits in the two validated tables.
    np.testing.assert_array_equal(x.start,v.start)
    assert x.chrom.eq(c).all() and v.chrom.eq(c).all()
    far=v.any_tss.gt(2000).to_numpy()
    distal=far&v.island.gt(2000).to_numpy()&v.island_unmasked.gt(2000).to_numpy()
    genes=masks['P20_high','00']
    active=masks['atac_loss','00']
    design,test=age_indices(e,a)
    adult=x[[f'total{i}' for i in design[2:]]].to_numpy(float).mean(1)
    assert adult.min()>=0 and adult.max()<=100
    band=np.minimum((adult//10).astype(int)*10,90)
    sets={k:masks[k,key] for k in GROUPS}
    for region in ['stable','loss','gain']:
        own=sets[region]
        for name,sel in [('far',far),('distal',distal),('P20',genes),('P20_far',genes&far),('atac_loss',active)]:
            sets[region+'_'+name]=own&sel
        for cut in BANDS:
            sets[region+'_C'+str(cut)]=own&(band==cut)
    assert all(len(v)==len(x) and v.dtype==bool for v in sets.values())
    return sets, test


def design(values,region):
    first,n=blocks(region)
    assert n.min()>=2 and values.shape==(len(region),P)
    # One weight per window, divided equally among its observations.
    centered=demean(values,first,n)
    w=centered/np.repeat(n,n)[:,None]
    m=np.empty((len(n),NPACK))
    for j,(k,l) in enumerate(zip(*TRI)):
        m[:,j]=np.add.reduceat(w[:,k]*centered[:,l],first)
    return first,n,w,m


def moment(v,first,n,w,xx):
    """Columns of v are T0,H0,T1,H1 per location for two independent libraries.

    Unweighted X'H separates exactly into contributions from s_w T and
    H-s_w T. Here s_w is the ratio of means within one window. When T=0,
    the amount term is zero. Preserve any H from the other measurement.

    In the second regression, weight X'X by mean T and use different
    replicate libraries for the local opportunity and the site terms.
    Both use identical, separately measured sequence predictors.
    """
    assert v.shape==(len(w),4) and np.isfinite(v).all()
    r=np.add.reduceat(v,first,axis=0)/n[:,None]
    ta,ha,tb,hb=r.T
    t=(ta+tb)/2
    h=(ha+hb)/2
    share=np.divide(h,t,out=np.zeros_like(t),where=t>0)
    slopes=np.empty((len(n),P,4))
    for j in range(4):
        slopes[:,:,j]=np.add.reduceat(w*v[:,j,None],first,axis=0)
    at,ah,bt,bh=np.moveaxis(slopes,2,0)
    portion=(at+bt)*share[:,None]/2
    ht=(ah+bh)/2
    ct=(at*tb[:,None]+bt*ta[:,None])/2
    ch=(ah*tb[:,None]+bh*ta[:,None])/2
    ca=(at*hb[:,None]+bt*ha[:,None])/2
    q=np.stack([(at+bt)/2,ht,portion,ht-portion,ct,ch,ca,ch-ca],axis=2)
    details=np.column_stack([t,h,t==0,(t==0)&(h!=0),h>t,(ta==0)|(tb==0),
                             (ha>ta)|(hb>tb),ta,ha,tb,hb])
    f=np.column_stack([details,xx,xx*t[:,None],q.reshape(len(n),-1),slopes.reshape(len(n),-1)])
    assert np.isfinite(f).all()
    return f


DETAIL=['T','H','zero_T','H_despite_zero','H_over_T','any_zero_T','any_H_over_T','T1','H1','T2','H2']
WIDTH=len(DETAIL)+2*NPACK+P*(len(SCORES)+4)


def calculate(c,frames,profiles,meta,focus):
    x,sets,pos,sub,win,code,_,_=prepare(c,frames)
    if focus=='He':
        grid=np.fromfile(published.GR/f'{c}_target.bin',dtype='<i4')
        loc=grid.searchsorted(pos[sub])
        np.testing.assert_array_equal(grid[loc],pos[sub])
        q,depth=published.he(c,meta,loc)
        mask=published.matches(c)[sub]&(depth.min(1)>=3)
        count=np.bincount(win[mask],minlength=len(x))
        mask&=count[win]>=2
        # Data from WGBS and TAB-seq can differ even at the same position.
        data=q[mask].reshape(-1,2,2,2)
        win,code=win[mask],code[mask]
    elif focus=='lab':
        data=laboratory(pos,sub,c).reshape(-1,16,5)
    else:raise ValueError(focus)
    scores=profiles[2][0,code][:,[LABELS.index(t) for t in FEATURES]]
    first,n,w,xx=design(scores,win)
    keep=win[first]
    if focus=='lab':
        np.testing.assert_array_equal(n,x.n)
    names=[];selected=[];held=[]
    for e,a in FOLDS:
        grp,idx=groups(c,x,sets,e,a)
        keys=list(grp)
        if names:assert names==keys
        names=keys
        selected.append(np.column_stack([grp[g][keep] for g in names]).astype(float))
        held.append(idx)
    records=[];mat=[]
    cache={}
    for k,((e,a),idx,flag) in enumerate(zip(FOLDS,held,selected)):
        key=str(e)+str(a)
        ns=flag.T@np.column_stack([np.ones(len(n)),n])
        for label in (LAB if focus=='lab' else OUTSIDE):
            for typed in ([False,True] if focus=='lab' else [False]):
                identity=(label,typed,tuple(idx[LAB.index(label)])) if focus=='lab' else (label,)
                if identity not in cache:
                    if focus=='lab':
                        y=data[:,idx[LAB.index(label)]]
                        total=y[:,:,1]+y[:,:,2] if typed else y[:,:,0]
                        pair=np.stack([total,y[:,:,2]],axis=2).reshape(-1,4)
                    else:
                        pair=data[:,OUTSIDE.index(label)].reshape(-1,4)
                    z=moment(pair,first,n,w,xx)
                    assert z.shape==(len(n),WIDTH)
                    # Save the four split summaries instead of the site matrices.
                    cache[identity]=[sel.T@z for sel in selected]
                title='lab_typed' if typed else focus
                for j,(group,(size,dyads)) in enumerate(zip(names,ns)):
                    if size<1:continue
                    rec=dict(chrom=c,series=title,group=group,split=key,
                             sample=label,index=len(mat),windows=int(size),dyads=int(dyads))
                    records.append(rec)
                    mat.append(cache[identity][k][j])
    return pd.DataFrame(records),np.stack(mat)


def collect(stage):
    f=HOME/stage
    f.mkdir(exist_ok=True,parents=True)
    frames=regions()
    profile=pref.load()
    meta=published.independent.control_meta() if stage=='He' else None
    files=[Path(__file__),BASE/'populations.py',BASE/'slopes.py',BASE/'published.py',
           TAB/'profile_hash.tsv',TAB/'grid.tsv',tiles.TAB/'panel_files.tsv',tiles.TAB/'tiles.tsv',
           tiles.TAB/'annotation_qc.tsv',tiles.TAB/'TAB_grid.tsv',TAB/'cross_assembly.tsv']
    stamp={v.name:hash_file(v) for v in files}
    results=[];info=[]
    for c in AUTO:
        t=monotonic()
        path=f/(c+'.npz');status=path.with_suffix('.json')
        if status.exists():
            note=json.loads(status.read_text())
            assert stamp==note['inputs'] and note['sha256']==hash_file(path)
            d=pd.read_parquet(path.with_suffix('.parquet'),use_threads=False)
            assert hash_file(path.with_suffix('.parquet'))==note['table']
            v=np.load(path)['v']
        else:
            d,v=calculate(c,frames,profile,meta,stage)
            d.to_parquet(path.with_suffix('.parquet'),index=False)
            np.savez_compressed(path,v=v)
            note=dict(inputs=stamp,sha256=hash_file(path),table=hash_file(path.with_suffix('.parquet')))
            tmp=status.with_suffix('.partial')
            tmp.write_text(json.dumps(note,indent=2));tmp.replace(status)
        assert np.array_equal(d['index'],np.arange(len(v))) and v.shape==(len(d),WIDTH)
        assert not d.duplicated(KEY+['sample']).any() and d.chrom.eq(c).all()
        results.append(v)
        info.append(d.assign(archive=note['sha256'],table=note['table']))
        print(c,stage,len(v),round(monotonic()-t,2),flush=True)
    final=pd.concat(info,ignore_index=True)
    final['record']=np.arange(len(final))
    z=TAB/f'decomposition_{stage}.npz'
    np.savez_compressed(z,v=np.concatenate(results),columns=DETAIL,features=FEATURES,scores=SCORES)
    with np.load(z) as f:np.testing.assert_array_equal(f['v'],np.concatenate(results))
    write(final,TAB/f'decomposition_{stage}_index.tsv.gz')
    print(z,hash_file(z),flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('source',choices=['lab','He'])
    collect(p.parse_args().source)
