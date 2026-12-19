# investigations/granule_dna/compare.py
"""Test the earlier specific predictions with a balanced sample or all available lanes."""
from aggregate import *
sys.path.insert(0,str(DIRECTION))
from paired import strand_profiles
from scipy.stats import t as student

NAMES=['gain','loss','gain_KR','gain_Aclow','gain_others','loss_ac','gain_neither_noac']
TERMS=['intercept','A','B','TM','D1','shiftA','shiftTM']
CELL=['T','M','H']
REGISTRY=read(DIRECTION/'results/common.tsv').set_index('chrom')
SPLITS=['11','12','21','22']
KEY=['mode','coverage','method','group','assay','endpoint']
TECH=['r1','r2','lane1','lane2','earliest','latest','high_quality','long','short','last_copy']


def source(phase,mode,check=True):
    meta=read(TAB/f'counts_{phase}.tsv').set_index('chrom')
    assert meta.index.tolist()==AUTO
    labels=None
    info=defaultdict(list)
    for c in AUTO:
        file=KEEP/'panels'/phase/(c+'.npz')
        p=TILES/(c+'.npz')
        if check:
            assert hash_file(file)==meta.at[c,'sha256'] and hash_file(p)==REGISTRY.at[c,'sha256']
        with np.load(p) as f:
            known=f['pos']
            for k in ['chrom','code','shift','region','masks']:info[k].append(f[k])
            if labels is None:labels=list(f['labels'])
            assert labels==list(f['labels'])
        with np.load(file) as f:
            np.testing.assert_array_equal(known,f['site'])
            assert f['rules'].tolist()==RULES and f['levels'].tolist()==[list(v) for v in CHEM]
            info['counts'].append(f['counts'][RULES.index(mode)])
            info['reference'].append(f['meth'])
    result={k:np.concatenate(v) for k,v in info.items()}
    result['membership']=dict(zip(labels,result.pop('masks').T))
    return result


def populations(data,s):
    h=data['membership']
    g=h['gain_'+s]
    l=h['loss_'+s]
    b=h['gain_both_'+s];a=h['gain_ac_loss_'+s]
    assert not np.any(g&l) and not np.any((b|a)&~g)
    return dict(gain=g,loss=l,gain_KR=b&~a,gain_Aclow=a&~b,gain_others=g&~a&~b,
                loss_ac=h['loss_ac_loss_'+s],gain_neither_noac=h['gain_neither_'+s]&~a)


def scores(info):
    a=strand_profiles(np.arange(4096))
    b=a[info['code']];d=a[info['shift']]
    design=np.column_stack([np.ones(len(b)),b[:,[0,1,2,6]],d[:,[0,2]]])
    sa=np.sign(b[:,0])
    rules={'aligned':sa*((np.abs(b[:,0])>=1)&(sa*b[:,2]>=.5)),
           'opposed':sa*((np.abs(b[:,0])>=1)&(sa*b[:,2]<=-.5)),
           'strong':sa*(abs(b[:,0])>=2),
           'shifted':np.sign(d[:,0])*((abs(d[:,0])>=1)&(np.sign(d[:,0])*d[:,2]>=.5))}
    return design,rules


def jack(z):
    total=z.sum(0,keepdims=True)
    return np.concatenate([total,total-z])


def features(c,y,weights=None):
    v=np.column_stack([np.ones(len(y)),y])
    if weights is not None:v*=weights[:,None]
    edges=c.searchsorted(np.arange(1,21))
    a=jack(np.stack([v[i:j].sum(0) for i,j in zip(edges[:-1],edges[1:])]))
    assert a[:,0].min()>0 and np.isfinite(a).all()
    return a[:,1:]/a[:,0,None]


def fit(x,y,c,validate):
    edges=c.searchsorted(np.arange(1,21))
    assert np.isfinite(y).all()
    z=np.column_stack([x,y])
    s=jack(np.stack([x[i:j].T@z[i:j] for i,j in zip(edges[:-1],edges[1:])]))
    if np.linalg.cond(s[:,:,:7]).max()>1.e4:raise ArithmeticError('ill conditioning')
    out=np.linalg.solve(s[:,:,:7],s[:,:,7:])
    if validate:
        np.testing.assert_allclose(np.linalg.lstsq(x,y,rcond=None)[0],out[0],atol=1.e-8)
    return out


def rate(data):
    z=data['counts'].astype('i4')
    c=z[...,1];n=z.sum(3)
    v=np.divide(100.*c,n,out=np.full(c.shape,np.nan),where=n>0)
    return v,n


def analyze(phase,mode):
    a=source(phase,mode)
    v,n=rate(a)
    ref=a['reference']
    r=np.divide(100.*ref[...,0],ref[...,1],where=ref[...,1]>0,out=np.full(ref.shape[:2],np.nan))
    x,rules=scores(a)
    ch=a['chrom'].astype('i4')
    assert np.min(np.diff(ch))>=0
    lookup=defaultdict(dict);counts=[];slots=[]
    def push(tag,quantity,z):
        assert z.shape==(20,2) and np.isfinite(z).all()
        if not (np.abs(z)<1.e5).all():raise ArithmeticError('check scale')
        known=dict(**tag,endpoint=quantity)
        for item,value in zip(['P7','P21','change'],[z[:,0],z[:,1],z[:,1]-z[:,0]]):
            key=tuple(known[q] for q in KEY)+(item,)
            lookup[key][tag['split']]=value
            slots.append(dict(**known,stage=item,estimate=value[0]))
    def eligible(meta,ix,minimum=100):
        used=np.flatnonzero(ix)
        j=ch[used]
        low=len(j)-np.bincount(j,minlength=20).max()
        genomic=j.astype('i8')*10**9+a['region'][used]
        counts.append(dict(**meta,n=len(used),windows=len(np.unique(genomic)),lowest=low,minimum=minimum))
        return used if low>=minimum else None
    both=n.min((1,2))
    series={'BS':v[:,::2],'OxBS':v[:,1::2],'combined':v[:,::2]-v[:,1::2]}
    bs=n[:,::2].min((1,2));ox=n[:,1::2].min((1,2))
    use_ref=ref[...,1].min(1)>=5
    for s in SPLITS:
        groups=populations(a,s)
        for g,flag in groups.items():
            if mode!='main' and g not in ['gain','loss','gain_KR','gain_Aclow']:continue
            base=dict(group=g,split=s,mode=mode)
            t=n.sum(2)
            # Allow a single represented strand for a separate dyad-total
            # validation against the public BS-only Methbase values.
            for scope,valid in [('any',t.min(1)>=1),('T_only',t[:,::2].min(1)>=1)]:
                item=dict(**base,coverage=scope,method='merged',assay='T')
                ids=eligible(item,flag&valid&use_ref)
                if ids is None:continue
                top=a['counts'][ids,...,1].sum(2)
                z=100.*top[:,::2]/t[ids,::2]
                y=np.column_stack([z,r[ids]])
                if scope=='any':y=np.column_stack([y,100.*top[:,1::2]/t[ids,1::2]])
                means=features(ch[ids],y)
                push(item,'total',means[:,:2])
                push(item,'Methbase',means[:,2:4])
                push(item,'vs_Methbase',means[:,:2]-means[:,2:4])
                if scope=='any':
                    push(dict(item,assay='M'),'total',means[:,4:6])
                    push(dict(item,assay='H'),'total',means[:,:2]-means[:,4:6])
                    push(dict(item,assay='H'),'negative',features(ch[ids],100.*(y[:,:2]<y[:,4:6])))
            depths=[1,3] if phase=='all' and mode=='main' else [1]
            for cutoff in depths:
                plans=[('T','paired',series['BS'],bs),('M','paired',series['OxBS'],ox)]
                if mode=='main' or phase=='all':
                    plans.extend([('T','same',series['BS'],both),('M','same',series['OxBS'],both),
                                  ('H','same',series['combined'],both)])
                for name,rule,profile,metric in plans:
                    field=rule+str(cutoff)
                    core=dict(**base,coverage=field,assay=name)
                    selected=flag&(metric>=cutoff)
                    i=eligible(dict(**core,method='score'),selected,200)
                    if i is None:continue
                    summary=fit(x[i],profile[i,:,0]-profile[i,:,1],ch[i],s=='11' and g=='gain')
                    for h,z in enumerate(TERMS):push(dict(**core,method='score'),z,summary[:,h,:])
                    push(dict(**core,method='score'),'mean',features(ch[i],profile[i].mean(2)))
                    if mode!='main' and g not in ['gain','loss']:continue
                    for align,sgn in rules.items():
                        if mode!='main' and align not in ['aligned','strong']:continue
                        if g not in ['gain','loss'] and align!='strong':continue
                        item=dict(**core,method=align)
                        k=eligible(item,selected&(sgn!=0))
                        if k is None:continue
                        high=profile[k,:,(sgn[k]<0).astype(int)]
                        low=profile[k,:,(sgn[k]>=0).astype(int)]
                        arr=[high,low,high-low]
                        if name!='H':arr.extend([high*(1-low/100),low*(1-high/100)])
                        values=features(ch[k],np.column_stack(arr))
                        np.testing.assert_allclose(values[:,:2]-values[:,2:4],values[:,4:6],atol=1.e-8)
                        for h,end in enumerate(['higher','lower','gap']):push(item,end,values[:,2*h:2*h+2])
                        if name!='H' and values[:,6:10].min()>0:
                            push(item,'conditional_log2',np.log2(values[:,6:8]/values[:,8:10]))
    for key,vectors in list(lookup.items()):
        group=key[3]
        for left,right in [('gain','loss'),('gain_KR','gain_Aclow')]:
            if group!=left:continue
            h=(*key[:3],right,*key[4:])
            if h not in lookup:continue
            tag=(*key[:3],left+'_minus_'+right,*key[4:])
            lookup[tag]={k:vectors[k]-lookup[h][k] for k in vectors.keys()&lookup[h].keys()}
    result=[]
    for key,z in lookup.items():
        if set(z)!=set(SPLITS):continue
        values=np.stack([z[k] for k in SPLITS])
        stat=values.mean(0)
        w=student.ppf(.975,18)*np.sqrt(18)*stat[1:].std()
        result.append(dict(zip(KEY+['stage'],key))|dict(value=stat[0],lo=stat[0]-w,hi=stat[0]+w,
              minimum=values[:,0].min(),maximum=values[:,0].max()))
    return pd.DataFrame(result),pd.DataFrame(counts),pd.DataFrame(slots)


def main():
    p=ArgumentParser()
    p.add_argument('tag',choices=STAGES)
    p.add_argument('scope',choices=['main','technical'])
    args=p.parse_args()
    destination=TAB/args.tag
    destination.mkdir(exist_ok=True)
    modes=['main'] if args.scope=='main' else TECH
    for mode in modes:
        y,coverage,all_scores=analyze(args.tag,mode)
        write(y,destination/f'{mode}.tsv.gz')
        write(coverage,destination/f'{mode}_coverage.tsv.gz')
        write(all_scores,destination/f'{mode}_screens.tsv.gz')
        print(mode,flush=True)
        test=y.query("coverage=='paired1' and assay=='T' and group in ['gain','loss','gain_minus_loss'] and "
                   "((endpoint=='gap' and method=='aligned') or (endpoint=='A' and method=='score'))")
        print(test.round(3).to_string(index=False),flush=True)
        if mode=='main':
            print(y.query("method=='merged' and coverage=='any' and group in ['gain_KR','gain_Aclow'] and endpoint=='total'").pivot(
              index=['group','assay'],columns='stage',values='value').round(3).to_string(),flush=True)


if __name__=='__main__':main()
