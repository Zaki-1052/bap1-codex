# investigations/sequence/cross_moments.py
"""Use different sex pools on the two sides of a covariance, within fixed windows.

The measurement-error interpretation requires common expected profiles and independent
errors conditional on them. It is a sensitivity analysis of observed variation.
"""
from populations import *
from slopes import LABELS,MODELS,demean
from summarize import ranges
from support import BASE,NORMAL
from argparse import ArgumentParser

SEQ=MODELS['common']
STATES=['t0','t1','h0','h1']
SQUARE=['t0x2','t1x2','t0*t1']
FULL2=[*STATES,*SQUARE,'h0x2','h1x2','t0*h0','t1*h1','h0*h1','t0*h1','t1*h0']
CUBE=['t0x3','t1x3','t0x2*t1','t0*t1x2']
CONTROL={
    'none':[],
    'P12':['t0'],'adult':['t1'],'linear':['t0','t1'],
    'quadratic':['t0','t1',*SQUARE],
    'cubic':['t0','t1',*SQUARE,*CUBE],
    'states':STATES,'states_and_total2':[*STATES,*SQUARE],
    'all_quadratic':FULL2
}
RESP=['total','H','M']
Y=[k+'_'+label for k in RESP for label in ['adult','P12','interaction']]
COVS=SEQ+FULL2+CUBE+Y
assert len(COVS)==len(set(COVS))


def features(m,depth):
    """Unbiased quadratic and cubic functions under conditional multinomial sampling.

    Total includes H. E[T*H] uses the off-diagonal sample pairs where the
    first call is modified and the other is H. Terms are centered to aid scaling.
    """
    t,h=m[:,0],m[:,2]
    assert np.all(t>=h-1e-9) and depth.min()>=3
    n=depth
    a=t*(n*t-1)/(n-1)
    b=h*(n*h-1)/(n-1)
    c=h*(n*t-1)/(n-1)
    d=a*(n*t-2)/(n-2)
    return (2*t-1,4*h-1,6*a-6*t+1,16*b-8*h+1,8*c-2*t-4*h+1,20*d-30*a+12*t-1)


def build(y,z):
    # y is [dyad, condition, 5 fields] for a single sex. The first three
    # fields are T, M and H in percentage points.
    t0,h0,t02,h02,th0,t03=features(y[:,0,:3]/100,y[:,0,4])
    t1,h1,t12,h12,th1,t13=features(y[:,2,:3]/100,y[:,2,4])
    baseline=np.column_stack([t0,t1,h0,h1,t02,t12,t0*t1,h02,h12,th0,th1,
                              h0*h1,t0*h1,t1*h0,t03,t13,t02*t1,t0*t12])
    young=y[:,1,:3]-y[:,0,:3]
    late=y[:,3,:3]-y[:,2,:3]
    response=np.stack([late,young,late-young],axis=-1)
    out=np.column_stack([z,baseline,response[:,[0,2,1],:].reshape(len(y),-1)])
    assert out.shape[1]==len(COVS) and np.isfinite(out).all()
    return out


def moment(x,y,region):
    first,n=blocks(region)
    assert n.min()>=2
    xa=demean(x,first,n)
    xb=demean(y,first,n)
    w=np.repeat(1/n,n)
    raw=(xa.T*w)@xb
    return (raw+raw.T)*.5


def extract(c,frames,profile,n_min=3):
    x,sets,pos,sub,region,code,shift,other=prepare(c,frames)
    keep=np.any(np.stack([t for (g,k),t in sets.items() if g in BASE+NORMAL]),axis=0)[region]
    loc=region[keep]
    y=laboratory(pos,sub[keep],c).reshape(-1,16,5)
    z=profile[2][0,code[keep]][:,[LABELS.index(k) for k in SEQ]]
    row=[];mat=[]
    for e,a in FOLDS:
        key=str(e)+str(a)
        held=age_indices(e,a)[1]
        ok=y[:,held.ravel(),4].min(1)>=n_min
        ng=np.bincount(loc[ok],minlength=len(x))
        ok&=ng[loc]>=2
        u=build(y[ok][:,held[:,0]],z[ok])
        v=build(y[ok][:,held[:,1]],z[ok])
        w=loc[ok]
        for group in BASE+NORMAL:
            flg=sets[group,'00' if group in BASE else key][w]
            if not flg.any():continue
            reg=w[flg]
            cov=moment(u[flg],v[flg],reg)
            assert np.all(np.diag(cov)[:len(SEQ)]>=-1e-8)
            row.append(dict(chrom=c,group=group,split=key,n_tiles=int(1+np.sum(np.diff(reg)!=0)),
                            n_dyads=len(reg),idx=len(row)))
            mat.append(cov)
    return pd.DataFrame(row),np.stack(mat)


def collect(depth):
    directory=KEEP/f'moments_{depth}'
    directory.mkdir(exist_ok=True)
    frames=regions()
    profiles=pref.load()
    allrows=[];data=[]
    sources=[Path(__file__),Path(__file__).parent/'populations.py',Path(__file__).parent/'slopes.py',
             TAB/'grid.tsv',TAB/'profile_hash.tsv',tiles.TAB/'tiles.tsv',tiles.TAB/'panel_files.tsv']
    code={k.name:hash_file(k) for k in sources}
    for c in AUTO:
        f=directory/(c+'.npz')
        j=f.with_suffix('.json')
        t=monotonic()
        if j.exists():
            info=json.loads(j.read_text())
            assert info['inputs']==code and info['sha256']==hash_file(f)
            frame=pd.DataFrame(info['rows'])
            matrix=np.load(f)['values']
        else:
            frame,matrix=extract(c,frames,profiles,n_min=depth)
            np.savez_compressed(f,values=matrix)
            np.testing.assert_array_equal(matrix,np.load(f)['values'])
            info=dict(inputs=code,sha256=hash_file(f),rows=frame.to_dict('records'))
            tmp=j.with_suffix('.partial');tmp.write_text(json.dumps(info,indent=2));tmp.replace(j)
        assert np.array_equal(frame.idx,np.arange(len(frame))) and len(frame)==len(matrix)
        allrows.append(frame.assign(sha256=info['sha256']));data.append(matrix)
        print(c,len(frame),round(monotonic()-t,2),flush=True)
    combined=pd.concat(allrows,ignore_index=True)
    write(combined,TAB/f'moments_{depth}_support.tsv')
    out=TAB/f'moments_{depth}.npz'
    np.savez_compressed(out,values=np.concatenate(data),fields=COVS)
    print(out,hash_file(out),flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('depth',choices=[3,8],type=int)
    collect(p.parse_args().depth)
