# investigations/dyads/neighbors.py
"""Compare nearby positions within elements, matched on independently measured control modCG."""
from site_counts import *

DEST=TMP/'neighbors'
DEST.mkdir(exist_ok=True)
PRIMARY='near200'
OUTPUT=['WT_train_S','WT_train_h','WT_train_share','WT_adult_S','mut_adult_S','WT_adult_M','WT_adult_H',
        'adult_S','adult_M','adult_H','adult_unresolved','WT_P12_S','WT_P12_H','P12_S','P12_M','P12_H',
        'interaction_S','control_age_S','WT_depth','mut_depth','WT_other','mut_other','GC_102','CG_102','distance']
PAIRS=[('B1F_B2F',0,1),('B1F_B2M',0,3),('B1M_B2F',2,1),('B1M_B2M',2,3),
       ('batch1',0,2),('batch2',1,3)]


def raw_counts(d):
    s=d['counts'].astype(float)
    n=s[:,:,2]+s[:,:,3]
    complete=n.min(axis=1)>0
    values=np.divide(100*s[:,:,:3],n[:,:,None],where=n[:,:,None]>0,out=np.full_like(s[:,:,:3],np.nan))
    other=np.divide(100*(s[:,:,4]-n),s[:,:,4],out=np.full_like(n,np.nan),where=s[:,:,4]>0)
    return values,n,other,complete


def values(d,counts,ii,jj):
    y,n,other,ok=counts
    tests=np.array([8+ii,8+jj])
    baseline=np.setdiff1d(np.arange(8,12),tests)
    assert len(np.intersect1d(tests,baseline))==0 and len(baseline)==len(tests)==2
    sel=y[:,baseline].mean(axis=1)
    c=y[:,tests].mean(axis=1)
    t=y[:,tests+4].mean(axis=1)
    a=y[:,:4].mean(axis=1)
    b=y[:,4:8].mean(axis=1)
    delta=t-c
    early=b-a
    m,h,mod=sel.T
    share=100*np.divide(h,m+h,where=(m+h)>0,out=np.full_like(m,np.nan))
    z=np.column_stack([mod,h,share,c[:,2],t[:,2],c[:,0],c[:,1],delta[:,2],delta[:,0],delta[:,1],
                 delta[:,2]-delta[:,0]-delta[:,1],a[:,2],a[:,1],early[:,2],early[:,0],early[:,1],
                 delta[:,2]-early[:,2],c[:,2]-a[:,2],n[:,tests].mean(1),n[:,tests+4].mean(1),
                 other[:,tests].mean(1),other[:,tests+4].mean(1),d['gc']*100./102,d['cg']])
    assert z.shape[1]==len(OUTPUT)-1
    valid=ok & np.isfinite(share)&(mod>=10)&(mod<90)&(d['ambig']==0)
    return z,valid


def pair_index(region,dyad):
    """All unordered pairs, with positions strictly ordered inside each locus."""
    order=np.lexsort((dyad,region))
    r=region[order]
    idx=np.arange(len(order))
    size=np.searchsorted(r,r,side='right')-idx-1
    i=np.repeat(idx,size)
    j=i+1+np.arange(len(i))-(np.cumsum(size)-size)[i]
    assert np.array_equal(r[i],r[j])
    a,b=order[i],order[j]
    assert np.all(dyad[a]<dyad[b])
    assert len(a)==sum(int(n)*(int(n)-1)//2 for n in np.unique(region,return_counts=True)[1])
    return a,b


def definitions(d,a,b,region_left,position,x,depth):
    high=position[a]-region_left
    low=position[b]-region_left
    distance=np.abs(position[a]-position[b])
    close=distance<=200
    inner=np.abs(high)<np.abs(low)
    outer=np.abs(high)>np.abs(low)
    strict=(depth[a]>=10)&(depth[b]>=10)
    usual=(depth[a]>=5)&(depth[b]>=5)
    timing=(np.abs(x[a,11]-x[b,11])<=5)&(np.abs(x[a,12]-x[b,12])<=5)
    tight=np.abs(x[a,0]-x[b,0])<=2.5
    context=(np.abs(x[a,22]-x[b,22])<10)&(np.abs(x[a,23]-x[b,23])<=2)
    motif=d['context'][a]==d['context'][b]
    return dict(all_distance=np.ones(len(a),bool),near200=close,near50=distance<=50,far500=distance>500,
                near_inward=close&inner,near_outward=close&outer,min5=close&usual,min10=close&strict,
                ctrl_tight=close&tight,matched_early=close&timing,matched_local=close&context,
                same_tetranucleotide=close&motif,matched_many=close&usual&tight&timing&context,
                cross_center=(high*low<0),near100=(distance<=100))


def totals(d,z,valid,raw,control,key,panel,window,c,save_detail):
    r,where=raw
    # Pre-filter individual positions. Selection uses only held-aside control values and reference sequence.
    keep=valid[where]
    r=r[keep];where=where[keep]
    if not len(r):return [],[]
    i,j=pair_index(r,d['pos'][where])
    left=where[i];right=where[j]
    gap=z[left,2]-z[right,2]
    match=(np.abs(gap)>=20-1.e-8)&(np.abs(z[left,0]-z[right,0])<=5+1.e-8)
    left,right,sign=left[match],right[match],gap[match]>0
    a=np.where(sign,left,right);b=np.where(sign,right,left)
    center=r[i[match]]
    dist=d['pos']
    cases=definitions(d,a,b,center,dist,z,control)
    # One vote per eligible element, then equal weights over eligible pairs in that element.
    rows=[];details=[]
    for rule,idx in cases.items():
        if not idx.any():continue
        u,v,mid=a[idx],b[idx],center[idx]
        locus,inv,n=np.unique(mid,return_inverse=True,return_counts=True)
        weight=1./n[inv]
        assert np.allclose(np.bincount(inv,weights=weight),1.)
        first=np.column_stack([z[u],abs(dist[u]-mid)])
        second=np.column_stack([z[v],abs(dist[v]-mid)])
        assert (np.isfinite(first)&np.isfinite(second)).all()
        h=dict(panel=panel,window=window,chrom=c,pair=key,rule=rule,n=len(locus),pairs=len(u),
               gap_sum=weight@np.abs(dist[u]-dist[v]))
        for role,table in [('high',first),('low',second)]:
            rows.append(dict(**h,role=role,**dict(zip(OUTPUT,weight@table))))
        if save_detail and rule==PRIMARY:
            # Values per eligible element for direct checks and robust sign summaries.
            y=np.column_stack([np.bincount(inv,weights=w*weight) for w in (first-second).T])
            details.append(pd.DataFrame(y,columns=OUTPUT).assign(center=locus,n_pairs=n,panel=panel,window=window,
                             chrom=c,pair=key))
    return rows,details


def run(c,meta,source):
    p=DATA/f'{c}.npz'
    assert hash_file(p)==meta.loc[c,'sha256']
    with np.load(p) as f:d={k:f[k] for k in f.files}
    z=raw_counts(d)
    mins=z[1][:,8:].min(axis=1)
    panels={}
    for row in source[source.chrom.eq(c)].itertuples():
        f=FOLDER/f'{row.panel}_{c}_{row.window}.npz'
        assert hash_file(f)==row.sha256
        with np.load(f) as g:
            ix=np.searchsorted(d['pos'],g['dyad'])
            assert np.array_equal(d['pos'][ix],g['dyad'])
            panels[row.panel,row.window]=(g['region'],ix)
    rows=[];details=[]
    for key,i,j in PAIRS:
        x,ok=values(d,z,i,j)
        for (panel,win),input_pair in panels.items():
            v,q=totals(d,x,ok,input_pair,mins,key,panel,win,c,True)
            rows.extend(v);details.extend(q)
    return pd.DataFrame(rows),pd.concat(details,ignore_index=True)


def summary(t):
    group=['panel','window','rule','pair']
    rows=[];sets=[]
    for keys,d in t.groupby(group):
        left=d[d.role.eq('high')].set_index('chrom').reindex(AUTO,fill_value=0)
        right=d[d.role.eq('low')].set_index('chrom').reindex(AUTO,fill_value=0)
        assert np.array_equal(left.n,right.n)
        n=omit(left.n.to_numpy())
        info=dict(**dict(zip(group,keys)),n=n[0],pairs=left.pairs.sum(),chromosomes=(left.n>0).sum(),
                  distance=left.gap_sum.sum()/n[0])
        sets.append(info)
        if n[0]<30 or (n[1:]<10).any():continue
        a=omit(left[OUTPUT].to_numpy())/n[:,None]
        b=omit(right[OUTPUT].to_numpy())/n[:,None]
        interval_values=interval(a-b)
        for i,name in enumerate(OUTPUT):
            rows.append(dict(**info,metric=name,high=a[0,i],low=b[0,i],
                              **{k:v[i] for k,v in interval_values.items()}))
    result=pd.DataFrame(rows)
    write(pd.DataFrame(sets),TAB/'nearby_support.tsv.gz')
    write(result,TAB/'nearby_splits.tsv.gz',float_format='%.10g')
    result['group']=np.where(result.pair.str.startswith('batch'),'batch','one_per_batch')
    obs=result.groupby(['panel','window','rule','group','metric']).agg(n_min=('n','min'),n_max=('n','max'),
                n_splits=('pair','size'),high=('high','mean'),low=('low','mean'),gap=('value','mean'),
                lo=('value','min'),hi=('value','max'),chr_min=('lo','min'),chr_max=('hi','max')).reset_index()
    write(obs,TAB/'nearby_summary.tsv.gz',float_format='%.10g')
    print(obs.query("group=='one_per_batch' and window=='flank' and panel in ['atac_loss','ub_gain','frank_Late'] and rule in ['near200','near50','matched_early','near_inward','near_outward']").
            pivot(index=['panel','rule','n_min','n_max'],columns='metric',values='gap')[
                ['WT_train_S','WT_adult_S','WT_adult_H','adult_S','adult_M','adult_H','WT_P12_S','P12_S','distance']].round(3).to_string())


def main():
    meta=read(TAB/'sites_with_counts.tsv').set_index('chrom')
    source=read(TAB/'conditional_inputs.tsv')
    log=[];parts=[]
    for c in AUTO:
        start=monotonic()
        x=DEST/f'{c}.tsv.gz'
        y=DEST/f'{c}.parquet'
        info=DEST/f'{c}.json'
        if not info.is_file():
            a,b=run(c,meta,source)
            write(a,x,float_format='%.13g')
            b.to_parquet(y,index=False,compression='zstd')
            checks=dict(chrom=c,sha=hash_file(x),intervals=hash_file(y),code=hash_file(Path(__file__)),source=meta.loc[c,'sha256'])
            info.write_text(json.dumps(checks,indent=2)+'\n')
        else:
            checks=json.loads(info.read_text())
            assert checks['code']==hash_file(Path(__file__)) and checks['source']==meta.loc[c,'sha256']
            assert checks['sha']==hash_file(x) and checks['intervals']==hash_file(y)
        log.append(checks)
        parts.append(read(x))
        print(c,'seconds',round(monotonic()-start,1),flush=True)
    data=pd.concat(parts,ignore_index=True)
    write(pd.DataFrame(log),TAB/'nearby_inputs.tsv')
    write(data,TAB/'nearby_by_chr.tsv.gz',float_format='%.12g')
    summary(data)


if __name__=='__main__':main()
