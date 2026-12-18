# investigations/valleys/read_support.py
"""Map the DNA subsets to realigned MIDPOINT CPM values. Keep a separate record for each library."""
from fate import *
from fragments import RAW
sys.path.insert(0,str(R/'investigations/development/code'))
from external_contrasts import test

FILTER=['proper','q30','unique','short','nucleosomal','long']
WIN=['core','near','flank']
WEIGHT=['observed','DNA','DNA_Ub','all_changes']
QC=R/'investigations/ring_dna/results'


def meta(key):
    m=read(TAB/f'fragments_{key}.tsv')
    if key=='base':
        t=read(QC/'ring_fragments.tsv').rename(columns={'dest':'product','condition':'gt'})
        t['assay']=np.where(t.role=='primary','ring','ring_extra')
        t['collection']=t.role
        t['name']=t['sample']
        t['assembly']='lab'
        m=pd.concat([m,t],ignore_index=True)
    assert m['sample'].is_unique
    return m


def read_matrix(x,m):
    packs=[]
    reference=x[['panel','row','chrom','center']]
    for r in m.itertuples():
        if r.assay.startswith('ring'):f=W/'retained/ring_dna/ring_reads'/(r.sample+'.parquet')
        else:f=RAW/(r.sample+'_'+r.assembly+'.parquet')
        assert hash_file(f)==r.product
        t=pd.read_parquet(f,use_threads=False)
        if 'id' in t:np.testing.assert_array_equal(t.id,x.panel+'_'+x.row.astype(str))
        else:assert t[reference.columns].equals(reference)
        d=[]
        for k in FILTER:
            size=getattr(r,k)
            assert int(size)>0
            hits=t[[k+'_'+str(n) for n in [200,500,2000]]].to_numpy(dtype='i8')
            assert np.all(hits[:,:-1]<=hits[:,1:])
            hits[:,2]-=hits[:,1]
            d.append(hits*(1.e6/size))
        packs.append(np.stack(d))
    values=np.stack(packs,axis=-1)
    assert values.shape==(6,len(x),3,len(m))
    return values


def sets():
    h=pd.read_parquet(TAB/'conditional_weights.parquet',use_threads=False)
    h=h[(h.subset=='early_only') & h.model.isin(WEIGHT)]
    for label,t in h.groupby(['early','late','model']):
        idx=t.x_index.to_numpy()
        assert len(idx)==len(set(idx))
        ab=t[['gain_weight','below_weight']].to_numpy().T
        np.testing.assert_allclose(ab.sum(1),1.)
        assert not np.any(ab[0]*ab[1]>0)
        yield label,idx,ab


def library_contrasts(x,m,data,assign):
    per=[];stats=[]
    for (early,late,mode),idx,ab in sets():
        assert x.ring_direction.iloc[idx][ab[0]>0].eq('gain').all()
        assert x.ring_direction.iloc[idx][ab[1]>0].eq('other').all()
        assert (x.panel.iloc[idx]=='ring').all()
        a=assign[(assign.early==early)&(assign.late==late)&(assign.cut==30)]
        assert a.iloc[idx].state.isin(['no_remnant','retained_part']).all()
        assert np.array_equal(a.center,x.center)
        header=dict(early=early,late=late,model=mode,ess1=1/(ab[0]@ab[0]),ess0=1/(ab[1]@ab[1]))
        for k,method in enumerate(FILTER):
            block=data[k,idx]
            means=(ab@block.reshape(len(idx),-1)).reshape(2,len(WIN),len(m))
            assert np.min(means)>0
            # Mean log CPM scaled to equivalent 401 bp, keeping the offset comparable between widths.
            logs=np.log2(block*(401./np.array([401.,1001.,3000.]))[None,:,None]+.25)
            center=(ab@logs.reshape(len(idx),-1)).reshape(2,len(WIN),len(m))
            for j,w in enumerate(WIN):
                one=np.log2(means[:,j])
                tests={'rate_gain':one[0],'rate_below':one[1],'ratio':one[0]-one[1],
                       'log_gain':center[0,j],'log_below':center[1,j],
                       'mean_log_diff':center[0,j]-center[1,j]}
                if w!='flank':
                    own=np.log2(means[:,j]/means[:,2])
                    tests.update(enrichment=own[0]-own[1],enrich_gain=own[0],enrich_below=own[1])
                for tag,values in tests.items():
                    per.append(m[['sample','assay','gt','collection']].copy().assign(**header,window=w,filter=method,
                               statistic=tag,value=values))
    # Every library supplies one mean across four overlapping, DNA-defined reference assignments.
    z=pd.concat(per,ignore_index=True)
    keys=['sample','assay','gt','collection','model','window','filter','statistic']
    summary=z.groupby(keys,as_index=False).agg(value=('value','mean'),n=('value','size'),
                min_split=('value','min'),max_split=('value','max'))
    assert summary.n.eq(4).all()
    for labels,v in summary.groupby(['assay','model','window','filter','statistic']):
        assay=labels[0]
        b=v
        if assay=='H3K4me3_late':
            b=v[v['sample']!='SRR37101533']
            assert len(b)==6
        assert b.groupby(['collection','gt']).size().unstack().diff(axis=1).iloc[:,1].eq(0).all()
        y=b.value.to_numpy()
        mut=b['gt'].eq('mut').values
        if assay=='ring_extra':
            cmp=dict(n_mut=1,n_ctrl=1,mut=y[mut].item(),wt=y[~mut].item(),delta=y[mut].item()-y[~mut].item())
        else:cmp=test(y,mut,b.collection)
        stats.append(dict(**dict(zip(keys[1:2]+keys[4:],labels)),**cmp))
    return z,summary,pd.DataFrame(stats)
