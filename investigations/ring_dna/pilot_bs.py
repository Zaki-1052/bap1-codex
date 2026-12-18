# investigations/ring_dna/pilot_bs.py
"""Does combined protection in the shallow pilot agree at CpGs covered in both genotypes?"""
from joint import *
from pack_wgbs import SAMPLES,TARGET
from itertools import product
from scipy.stats import t as student

MODES=['pooled']+[f'{i}_{j}' for i,j in product([0,1],[2,3])]
CORE=['both_active','both_other','ub_active','ub_other']


def loci():
    # This membership was selected only on adult histones. Full intervals are a wider sensitivity.
    y=read(TAB/'group_summits.tsv.gz')
    ref=pd.concat([coordinates(p).assign(panel=p)[COLUMNS+['row','panel','center']] for p in PANELS],ignore_index=True)
    a=y.merge(ref,on=['panel','row','center','chrom'],validate='1:1')
    assert len(a)==len(y)
    a['index']=np.arange(len(a))
    return a[['index','group','panel','row','chrom','start','end','center','N_core']]


def one_chrom(c,x):
    with np.load(TARGET/f'{c}.npz') as t:
        assert t['samples'].tolist()==SAMPLES
        w=t['counts']
        pos=t['pos']
    with np.load(C/f'{c}.npz') as t:
        np.testing.assert_array_equal(t['pos'],pos)
        observed=t['rates'].min(axis=(1,2))>=0
    p,raw=count_matrix('adult',c)
    np.testing.assert_array_equal(p,pos)
    den=raw[:,:,2].astype('i8')+raw[:,:,3]
    common=observed&(den>0).all(1)
    f=(w.sum((1,2))>0)&common
    w=w[f].astype('i8')
    data=100.*raw[f,:,2]/den[f]
    y=data[:,4:].mean(1)-data[:,:4].mean(1)
    centers=x.center.to_numpy()
    a,b=centers-200,centers+201
    s=pos[common]
    np.testing.assert_array_equal(s.searchsorted(b)-s.searchsorted(a),x.N_core)
    pos=pos[f]
    frames=[]
    for mode in MODES:
        if mode=='pooled':h=w.reshape(len(w),2,2,2).sum(2)
        else:h=w[:,[int(n) for n in mode.split('_')],:]
        n=h.sum(2)
        observed=(n>0).all(1)
        rate=100.*h[observed,:,0]/n[observed]
        values=np.column_stack([rate,y[observed],n[observed]])
        for tag,left,right in [('core',a,b),('near',centers-500,centers+501),
                               ('body',x.start.to_numpy(),x.end.to_numpy())]:
            k,avg=site_means(pos[observed],values,left,right)
            z=x[['index','panel','chrom','row','group']].copy().assign(region=tag,mode=mode,n=k)
            z[['wt','mut','evoC','wt_depth','mut_depth']]=avg
            z['pilot']=z.mut-z.wt
            frames.append(z)
    return pd.concat(frames,ignore_index=True)


def test(seg):
    details=[]
    for (panel,method,region),t in seg.groupby(['panel','mode','region']):
        assert t['index'].is_unique
        out={}
        for group in CORE:
            q=t[t.group.eq(group)]
            v=q[q.n.gt(0)]
            h=dict(panel=panel,region=region,mode=method,group=group,loci=len(q),used=len(v),sites=v.n.sum())
            if not len(v):
                details.append(h)
                continue
            series=v[['pilot','evoC']].to_numpy(dtype=float)
            pop=np.stack([series.mean(0)]+[series[v.chrom.ne(c)].mean(0) if v.chrom.ne(c).any() else [np.nan,np.nan] for c in AUTO])
            out[group]=pop
            h['pilot_site']=np.average(v.pilot,weights=v.n)
            h['evoC_site']=np.average(v.evoC,weights=v.n)
            details.append(h)
        last=len(details)-4
        contrasts=[('gap_gain',[1,-1,0,0]),('gap_other',[0,0,1,-1]),('additional',[1,-1,-1,1])]
        for name,vec in contrasts:
            if not all(k in out for k,s in zip(CORE,vec) if s):continue
            out[name]=sum(s*out[k] for k,s in zip(CORE,vec) if s)
            details.append(dict(panel=panel,region=region,mode=method,group=name))
        for row in details[last:]:
            if row['group'] not in out:continue
            a=out[row['group']]
            radius=student.ppf(.975,18)*np.sqrt((18/19)*np.sum((a[1:]-a[1:].mean(0))**2,axis=0))
            for j,field in enumerate(['pilot','evoC']):
                row[field]=a[0,j]
                row[field+'_lower']=a[0,j]-radius[j]
                row[field+'_upper']=a[0,j]+radius[j]
    return pd.DataFrame(details)


if __name__=='__main__':
    x=loci()
    seg=pd.concat([one_chrom(c,x[x.chrom.eq(c)]) for c in AUTO],ignore_index=True)
    write(seg,TAB/'pilot_coverage.tsv.gz',float_format='%.9g')
    v=test(seg)
    write(v,TAB/'pilot_bs.tsv',float_format='%.9g')
    print(v.query("panel=='ub' and mode=='pooled'").round(3).to_string(index=False))
