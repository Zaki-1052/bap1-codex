# investigations/counts/exact_sites.py
"""Re-evaluate signed change, co-change and the contribution of shared read counts at fixed loci."""
from regional_check import *
sys.path.insert(0,str(R/'investigations/dyads'))
from moments import panels
from contrasts import omit,interval
from time import monotonic
import zipfile

SELECT=['genes','grid','P20_Q1','P20_Q5','atac_gain','atac_loss','atac_other','ub_gain','ub_other','ub_loss','ac_loss',
        'ring_gain','ring_loss','frank_Early','frank_Late']
IDS=qc_samples().query("stage=='adult'").reset_index(drop=True)
assert list(IDS.batch)==[1,2]*4 and list(IDS.condition)==['control']*4+['mutant']*4
CACHE=W/'retained/quant/check_sites'
CACHE.mkdir(exist_ok=True,parents=True)

def load(chrom):
    f=W/f'retained/quant/adult/{chrom}.npz'
    q=read(OUTDIR/'aligned.tsv').set_index('chrom').loc[chrom]
    assert q.sha256==hash_file(f)
    pos,v=count_matrix('adult',chrom)
    with np.load(C/f'{chrom}.npz') as z:
        np.testing.assert_array_equal(z['pos'],pos)
        old=z['rates']
        assert z['sample_id'][8:].tolist()==IDS.sample_id.to_list()
    depth=v[:,:,2]+v[:,:,3]
    keep=depth.min(axis=1)>0
    previous=(old>=0).all(axis=(1,2))
    assert sum(keep)==q.adult_new and sum(keep&previous)==q.both
    sets={'intersection':keep&previous,'adult':keep,'mean10':keep&(depth.mean(axis=1)>=10),
          'min2':keep&(depth.min(axis=1)>=2),'min5':keep&(depth.min(axis=1)>=5),
          'min10':keep&(depth.min(axis=1)>=10),
          'balanced':keep&(depth.min(axis=1)>=5)&(depth.max(axis=1)<=60)&(depth.max(axis=1)<=3*depth.min(axis=1))}
    return pos,v,depth,old,sets


def summary_variables(v,n,older):
    # n>=1 here. Use explicit zero placeholders exclusively for statistics that require
    # additional coverage and are never reported without it. Check the mask on output.
    m,h,s=(v[:,:,:3].astype(float)*100/n[:,:,None]).transpose(2,0,1)
    assert np.isfinite(m).all() and np.max(m+h-s)<1.e-7
    held={}
    for label,arr in [('M',m),('H',h),('S',s),('Z',s-m-h),('N',n)]:
        for i,u in enumerate(arr.T):held[label+str(i)]=u
    def shifts(m,h):
        dm=m[:,4:]-m[:,:4]
        dh=h[:,4:]-h[:,:4]
        raw=dm.mean(1)*dh.mean(1)
        cross=(dm[:,::2].mean(1)*dh[:,1::2].mean(1)+dm[:,1::2].mean(1)*dh[:,::2].mean(1))/2
        # Within genotype, average over distinct libraries. Cross genotypes use every combination.
        between=np.zeros(len(m))
        for a,b in [(m[:,:4],h[:,:4]),(m[:,4:],h[:,4:])]:
            between+=(a.sum(1)*b.sum(1)-(a*b).sum(1))/12.
        between-=m[:,:4].mean(1)*h[:,4:].mean(1)+h[:,:4].mean(1)*m[:,4:].mean(1)
        return raw,cross,between
    shared,cross,distinct=shifts(m,h)
    held.update(shared=shared,cross=cross,distinct=distinct)
    term=np.divide(m*h,n-1,out=np.zeros_like(m),where=n>1)
    held['counterterm']=term.sum(1)/16
    held['corrected']=shared+held['counterterm']
    a,b=(older.astype(float)/10).transpose(2,0,1)
    held['old_shared'],held['old_cross'],_=shifts(a,b)
    held['old_M']=a[:,4:].mean(1)-a[:,:4].mean(1)
    held['old_H']=b[:,4:].mean(1)-b[:,:4].mean(1)
    # Metadata for suppressing terms without their required inputs.
    held['any_low']=(n<=1).any(axis=1)
    held['any_old_missing']=(older<0).any(axis=(1,2))
    # State products at a dyad. Complement of full s is directly observed unmodified C.
    u=100-s
    mean=lambda a:a.mean(axis=1)
    a,b,c,d,p,q=map(mean,[m[:,:4],m[:,4:],h[:,:4],h[:,4:],u[:,:4],u[:,4:]])
    held.update(HM=a*d,MH=b*c,HU=p*d,UH=q*c,SU=p*(100-q),US=q*(100-p))
    # Flat matrix also supplies count-weighted estimates per observation, before averaging loci.
    x=np.column_stack(list(held.values())+[v[:,:,:3].reshape(len(v),-1),n])
    return x,list(held)


def bounds(pos,t,zone):
    if zone=='body':
        return np.searchsorted(pos,t.start),np.searchsorted(pos,t.end),None,None
    center=t.center.to_numpy()
    r=200 if zone=='core' else 2000
    a,b=np.searchsorted(pos,center-r),np.searchsorted(pos,center+r+1)
    if zone=='core':return a,b,None,None
    return a,b,np.searchsorted(pos,center-500),np.searchsorted(pos,center+501)


def chromosome(chrom,groups):
    start=monotonic()
    pos,v,n,old,sets=load(chrom)
    rows=[]
    # Compute once per chromosome. Retain every usable position including those absent from old support.
    base=sets['adult']
    x,names=summary_variables(v[base],n[base],old[base,8:])
    for mask,ok in sets.items():
        assert not np.any(ok&~base)
        p=pos[ok]
        total=np.zeros((len(p)+1,x.shape[1]),np.float64)
        np.cumsum(x if mask=='adult' else x[ok[base]],axis=0,dtype=np.float64,out=total[1:])
        for name,q in groups:
            t=q[q.chrom.eq(chrom)]
            blocks={}
            spans=['body'] if 'ncg' in t else ['core','flank']
            good=np.ones(len(t),bool)
            for zone in spans:
                a,b,i,j=bounds(p,t,zone)
                val=total[b]-total[a]
                size=b-a
                if i is not None:
                    val-=total[j]-total[i]
                    size-=j-i
                assert size.min()>=0
                good&=size>=(20 if zone=='body' else 1)
                blocks[zone]=(val,size)
            for key,(val,size) in blocks.items():
                val=val[good]
                ct=size[good]
                if not len(ct):continue
                summary=dict(zip(names,(val[:,:len(names)]/ct[:,None]).sum(axis=0)))
                if mask not in ['min2','min5','min10','balanced']:
                    for k in ['counterterm','corrected']:summary[k]=np.nan
                else:assert abs(summary['any_low'])<1.e-4
                if mask!='intersection':
                    for k in ['old_shared','old_cross','old_M','old_H']:summary[k]=np.nan
                else:assert abs(summary['any_old_missing'])<1.e-4
                counts=val[:,len(names):-8].reshape(len(val),8,3)
                coverage=val[:,-8:]
                assert coverage.min()>=ct.min()
                rates=100*counts/coverage[:,:,None]
                assert np.max(rates.sum(axis=2))<=200.00001 and np.min(rates)>=-1.e-6
                for j,label in enumerate(['M','H','S']):
                    for k,z in enumerate(rates[:,:,j].sum(axis=0)):summary['read_'+label+str(k)]=z
                rows.append(dict(chrom=chrom,panel=name,window=key,support=mask,n=len(ct),sites=ct.sum(),**summary))
        del total
    print(chrom,len(rows),'elapsed',round(monotonic()-start,2),flush=True)
    return pd.DataFrame(rows)


def report(df):
    keys=['panel','window','support']
    outputs=[];individual=[]
    for label,t in df.groupby(keys):
        r=t.set_index('chrom').loc[AUTO]
        counts=omit(r.n.to_numpy())
        sites=omit(r.sites.to_numpy())
        head={**dict(zip(keys,label)),'n':counts[0],'sites':sites[0]}
        def get(k):
            return omit(r[k].to_numpy())/counts
        measures={}
        for mark in ['M','H','S','Z','N','read_M','read_H','read_S']:
            z=np.column_stack([get(mark+str(i)) for i in range(8)])
            delta=z[:,4:]-z[:,:4]
            measures[mark]=delta.mean(axis=1)
            for j,sid in enumerate(IDS.sample_id):individual.append(dict(**head,mark=mark,sample_id=sid,value=z[0,j]))
        for col in ['shared','cross','distinct','corrected','counterterm','old_shared','old_cross','old_M','old_H']:
            z=get(col)
            if not np.isfinite(z).all():
                assert col in ['old_shared','old_cross','old_M','old_H','corrected','counterterm'] and np.isnan(z).all()
                continue
            measures[col]=z
        if 'corrected' in measures:measures['corrected_minus_cross']=get('corrected')-get('cross')
        measures['log_HM']=np.log2(get('HM')/get('MH'))
        measures['log_SU']=np.log2(get('SU')/get('US'))
        measures['excluded_untyped']=measures['M']+measures['H']
        np.testing.assert_allclose(measures['S']-measures['Z'],measures['excluded_untyped'],atol=1.e-5)
        for key,values in measures.items():outputs.append({**head,'metric':key,**interval(values)})
    d=pd.DataFrame(outputs)
    write(d,OUTDIR/'site_results.tsv',float_format='%.10g')
    write(pd.DataFrame(individual),OUTDIR/'site_pools.tsv.gz',float_format='%.10g')
    y=d.query("panel in ['atac_loss','ub_gain','genes','grid'] and support in ['intersection','min2','min10']")
    print(y.pivot(index=keys,columns='metric',values='value')[['M','H','S','Z','read_S','shared','counterterm','corrected',
                    'distinct','cross','old_cross','log_HM','log_SU']].round(4).to_string())


def main():
    g=[(name,t) for name,t in panels() if name in SELECT]
    assert len(g)==len(SELECT)
    rows=[];sources=[]
    for c in AUTO:
        path=CACHE/(c+'.tsv')
        marker=path.with_suffix('.json')
        if marker.is_file():
            d=json.loads(marker.read_text())
            assert d['sha']==hash_file(path) and d['code']==hash_file(Path(__file__))
        else:
            result=chromosome(c,g)
            write(result,path,float_format='%.15g')
            d=dict(chrom=c,sha=hash_file(path),code=hash_file(Path(__file__)))
            marker.write_text(json.dumps(d,indent=2)+'\n')
        rows.append(read(path));sources.append(d)
    t=pd.concat(rows,ignore_index=True)
    write(t,OUTDIR/'site_by_chr.tsv.gz',float_format='%.14g')
    write(pd.DataFrame(sources),OUTDIR/'site_inputs.tsv')
    report(t)


if __name__=='__main__':main()
