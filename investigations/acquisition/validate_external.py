# investigations/acquisition/validate_external.py
"""Independent adult state and aging contrasts and a genotype check in shared pilot donors."""
from independent import *
from trajectory import FOLDS,age_indices,jack_sum,margins
from collections import defaultdict
CHECK=TAB/'independent_grid.tsv'
PASS=['all','both','neither','k4_alone','ring_alone','k4','atac','ac_loss','ac']
POOLS=['P12_ctrl','P12_mut','adult_ctrl','adult_mut']


def prepared(c,category,mode,records):
    file=OTHER/f'{c}_{category}_{mode}.parquet'
    row=records[(records.chrom==c)&(records.category==category)&(records['mode']==mode)]
    assert hash_file(file)==row.sha256.item()
    a=pd.read_parquet(file,use_threads=False)
    assert len(a)==row.windows.item() and a.id.is_unique
    assert a.n.gt(0).sum()==row.any_cg.item()
    return a


def measured(x,e,a,sex,mode):
    _,held=age_indices(e,a)
    if sex!='both':held=held[:,[{'F':0,'M':1}[sex]]]
    out={}
    for form in ['total','hmc']:
        y=x[[f'{form}{i}' for i in held.ravel()]].to_numpy(float).reshape(len(x),4,-1)
        v=y.mean(axis=2)
        for j,k in enumerate(POOLS):out[form+'_'+k]=v[:,j]
        out[form+'_adult']=v[:,3]-v[:,2]
        out[form+'_normal']=v[:,2]-v[:,0]
        out[form+'_interaction']=v[:,3]-v[:,2]-v[:,1]+v[:,0]
    if mode.startswith('he'):
        for name in PUBLIC:out[name]=x[name].to_numpy(dtype=float)
        for k in ['W','T']:
            u=(out[k+'7_1']+out[k+'7_2'])/2
            v=(out[k+'79_1']+out[k+'79_2'])/2
            out[k+'7']=u
            out[k+'79']=v
            out[k+'_older']=v-u
            name='total' if k=='W' else 'hmc'
            out['He_minus_ctrl_'+k]=u-out[name+'_adult_ctrl']
            out['He_minus_P12_'+k]=u-out[name+'_P12_ctrl']
    else:
        assert (mode=='b1' and a==2) or (mode=='b2' and a==1)
        assert sex=='M'
        out['pilot_ctrl']=x.pilot_control.to_numpy(dtype=float)
        out['pilot_mut']=x.pilot_mutant.to_numpy(dtype=float)
        out['pilot']=out['pilot_mut']-out['pilot_ctrl']
    return pd.DataFrame(out)


def collect(rows,q,meta,use_chrom,y,n,w=None):
    # Compact sufficient statistics by chromosome, holding weights and all libraries fixed.
    if len(n)<3:return
    if w is None:w=np.ones(len(n))
    assert np.isfinite(y).all() and w.min()>0 and n.min()>0
    cols=q
    data=np.column_stack([np.ones(len(y)),n,w,w*w,y*w[:,None]])
    ch=pd.Categorical(use_chrom,categories=AUTO).codes
    assert min(ch)>=0
    sums=np.stack([np.bincount(ch,weights=series,minlength=19) for series in data.T],axis=1)
    value=jack_sum(sums)
    if np.min(value[1:,0])==0:return
    result=value[:,4:]/value[:,[2]]
    np.testing.assert_allclose(result[0],np.average(y,axis=0,weights=w),atol=1.e-7)
    entry=dict(**meta,n=len(y),n_cg=int(n.sum()),n_chr=int((sums[:,0]>0).sum()),ess=w.sum()**2/(w@w),
               weight=w.sum(),**dict(zip(cols,result[0])))
    rows.append((entry,result,cols))


def screendata(c):
    columns=['chrom','start','n','clean','wide',*[f'total{i}' for i in range(16)]]
    return load(c,columns).query('clean and n>=5').reset_index(drop=True)


def table(records,mode,category):
    data=pd.concat([prepared(c,category,mode,records) for c in AUTO],ignore_index=True)
    assert not data.duplicated(['chrom','id']).any()
    return data


def keyed(label):
    return pd.MultiIndex.from_arrays([label.chrom,label.start])


def full(rows,records,mode):
    he=mode.startswith('he')
    d=table(records,mode,'tiles')
    x=pd.concat([screendata(c) for c in AUTO],ignore_index=True)
    assert np.array_equal(x.start,d.start) and np.array_equal(x.chrom,d.chrom)
    assignments=pd.read_parquet(TAB/'age_weights.parquet',use_threads=False)
    panel=pd.read_parquet(TAB/'windows.parquet',use_threads=False)
    mapping=keyed(d)
    loc=mapping.get_indexer(keyed(panel))
    assert min(loc)>=0 and not panel.duplicated(['chrom','start']).any()
    assert np.array_equal(x.wide.values[loc],np.ones(len(loc),bool))
    for e,a in FOLDS:
        if not he and (3-a)!=int(mode[1]):continue
        sex0='both' if he else 'M'
        v=measured(d,e,a,sex0,mode)
        qc=v.to_numpy()
        count=d.n.to_numpy();c=d.chrom.to_numpy()
        header=dict(mode=mode,early=e,late=a)
        # Check directly that the downstream window positions are exactly the original ones.
        ids,_=age_indices(e,a)
        rates=x[[f'total{j}' for j in ids]].to_numpy(float)
        screen=(rates[:,2]+rates[:,3]-rates[:,0]-rates[:,1])/2
        for direction,sign in [('gain',1),('loss',-1)]:
            t=panel[direction+str(e)+str(a)].to_numpy()
            assert np.array_equal(sign*screen[loc]>=20,t)
            assert t.sum()==np.sum((sign*screen>=20)&x.wide.values)
            hit=t&(count[loc]>0)
            for unit in ['tiles','dyads']:
                for key in PASS:
                    keep=hit if key=='all' else hit&panel['flag_'+key].to_numpy()
                    ii=loc[keep]
                    total=t if key=='all' else t&panel['flag_'+key].to_numpy()
                    meta=dict(**header,definition='lab_'+unit,group=direction,sex=sex0,signal=key,n_initial=int(total.sum()))
                    wt=None if unit=='tiles' else count[ii]
                    collect(rows,list(v),meta,c[ii],qc[ii],count[ii],wt)
        # External adult endpoint replaces the lab adult reference, with no reuse of those animals.
        if he and a==1:
            # The externally selected set is the same under either choice of lab adult test batch.
            early=d[[f'total{j}' for j in ids[:2]]].mean(axis=1,skipna=False)
            s=v.W7-early
            for k in [1,2]:
                alt=measured(d,e,k,'both',mode)
                for direction,sign in [('gain',1),('loss',-1)]:
                    pick=np.flatnonzero((sign*s>=20)&(d.n>=5))
                    meta=dict(mode=mode,early=e,late=k,definition='external_age',group=direction,sex='both',signal='all',
                              n_initial=int((d.n>=5).sum()))
                    collect(rows,list(alt),meta,c[pick],alt.to_numpy()[pick],count[pick])
        for sex in (['F','M'] if he else ['M']):
            s1=assignments.query('early==@e and late==@a and held_sex==@sex').copy()
            km=mapping.get_indexer(keyed(s1))
            assert min(km)>=0 and len(np.unique(km))==len(km)
            measured_match=measured(d.iloc[km].reset_index(drop=True),e,a,sex,mode)
            for direction in ['gain','loss']:
                group=s1.arm.eq(direction).values
                assert np.isclose(s1.weight[group].sum(),1.)
                for min_sites in ([1,5] if he else [1]):
                    keep=group&(count[km]>=min_sites)
                    ix=km[keep]
                    meta=dict(**header,definition='matched_'+str(min_sites),group=direction,sex=sex,
                              signal='all',n_initial=int(group.sum()))
                    collect(rows,list(measured_match),meta,c[ix],measured_match.values[keep],count[ix],
                            s1.weight.to_numpy()[keep])
        print(mode,e,a,len(rows),flush=True)


def summits(rows,records,mode):
    frame=table(records,mode,'sites')
    assert frame.id.is_unique
    lab=pd.read_parquet(TAB/'ring_early_only.parquet',use_threads=False)
    for e,a in FOLDS:
        if mode.startswith('b') and (3-a)!=int(mode[1]):continue
        sex='both' if mode.startswith('he') else 'M'
        q=lab[(lab.early==e)&(lab.late==a)].reset_index(drop=True)
        x=frame.set_index('id').loc[q.row].reset_index()
        assert np.array_equal(x.chrom,q.chrom) and np.array_equal(x.start,q.center-200)
        v=measured(x,e,a,sex,mode)
        for key in ['all','distal']:
            for label in ['R_gain','R_below']:
                z=q.group.eq(label).values
                if key=='distal':z&=q.distal.to_numpy()
                ok=z&(x.n>0).values
                h=dict(mode=mode,early=e,late=a,group=label,sex=sex,definition='RING',signal=key,n_initial=int(z.sum()))
                collect(rows,list(v),h,x.chrom[ok],v.values[ok],x.n.values[ok])


def summarize(s):
    cols=['mode','definition','group','signal']
    records=[];out=[]
    groups=defaultdict(list)
    for q,v,names in s:
        key=tuple(q[k] for k in cols)
        groups[key].append((q,v,names))
        records.append(q)
    write(pd.DataFrame(records),TAB/'outside_splits.tsv.gz',float_format='%.11g')
    def summary(k,results,name0):
        meta=dict(zip(cols,k))
        q=groups[k]
        m=np.stack(results)
        mean=m.mean(axis=0)
        lo,hi=margins(mean)
        n=[y[0]['n'] for y in q]
        denom=[y[0]['n_initial'] for y in q]
        common=dict(**meta,against=name0,n_min=min(n),n_max=max(n),all_min=min(denom),all_max=max(denom),splits=len(q))
        for j,feature in enumerate(q[0][2]):
            out.append(dict(**common,measure=feature,value=mean[0,j],lo=lo[j],hi=hi[j],
                       smallest=m[:,0,j].min(),largest=m[:,0,j].max()))
    for key,q in groups.items():
        model,how,group,signal=key
        expected=(4 if model.startswith('he') else 2)*(2 if model.startswith('he') and how.startswith('matched') else 1)
        if len(q)!=expected:
            print('insufficient support',key,len(q),expected,flush=True)
            continue
        summary(key,[v for _,v,_ in q],'')
        def compare_group(alt):
            h=groups.get(alt,[])
            if len(h)!=expected:return
            assert all((a['early'],a['late'],a['sex'],na)==(b['early'],b['late'],b['sex'],nb)
                       for (a,_,na),(b,_,nb) in zip(q,h))
            summary(key,[u[1]-v[1] for u,v in zip(q,h)],alt[2] if alt[2]!=group else alt[3])
        if group=='loss':compare_group((model,how,'gain',signal))
        if group=='R_gain':compare_group((model,how,'R_below',signal))
        if signal=='both':compare_group((model,how,group,'neither'))
    z=pd.DataFrame(out)
    write(z,TAB/'outside.tsv.gz',float_format='%.10g')
    return z


def main():
    records=read(CHECK)
    ans=[]
    for mode in ['b1','b2','he5','he3']:
        full(ans,records,mode)
        summits(ans,records,mode)
    z=summarize(ans)
    print(z.query("mode in ['b1','b2'] and measure=='pilot' and definition in ['lab_tiles','matched_1','RING'] and "
                  "signal in ['both','all','neither','ac_loss']").round(3).to_string(index=False))
    r=z.query("mode=='he5' and measure in ['W7','T7','W_older','T_older','total_adult_ctrl','total_adult','hmc_adult_ctrl',"
              "'hmc_adult'] and definition in ['external_age','matched_1','lab_tiles','RING'] and signal=='all' and against==''")
    print(r.pivot(index=['definition','group','n_min','n_max'],columns='measure',values='value').round(2).to_string())


if __name__=='__main__':main()
