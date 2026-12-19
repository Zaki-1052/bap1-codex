# investigations/polycomb/code/coding_counts.py
"""Count fragment midpoints over gene regions, including the original RefSeq and masked alternatives."""
import fragment_quant as fq
from anchors import *
from datetime import datetime,timezone
from tempfile import TemporaryDirectory
from io import StringIO
import json,subprocess,shlex,argparse
BEDTOOLS=Path(os.environ['MARINER'])/'bin/bedtools'
LONG=R/'investigations/long_genes/results'
METHODS=['map30','unique','mono','all']
N_LIBS={'normal':4,'early':8,'adult':8,'me1':8,'ac':10,'ub':12,'k4':7}

def fixed_long_intervals():
    """Recreate complete clean tiles from the independent long-transcript study."""
    f=LONG/'genes.tsv.gz'
    x=read(f)
    g=x[[*COLUMNS,'gid']].rename(columns={'gid':'id'})
    assert g.id.is_unique
    g['start']=((g.start+999)//1000)*1000
    g['end']=g.end//1000*1000
    assert (g.start<g.end).all()
    masks=pd.concat(list(blacklists().values()),ignore_index=True)
    masks=masks[masks.chrom.isin(AUTO)].copy()
    # Excluding an entire touched 1 kb tile amounts to rounding the mask out to the next boundaries.
    masks['start']=masks.start//1000*1000
    masks['end']=(masks.end+999)//1000*1000
    with TemporaryDirectory(dir=SCRATCH) as p:
        whole=Path(p)/'gene.bed'; bad=Path(p)/'mask.bed'
        g.sort_values(COLUMNS).to_csv(whole,sep='\t',index=False,header=False)
        masks[COLUMNS].sort_values(COLUMNS).to_csv(bad,sep='\t',index=False,header=False)
        cmd=[str(BEDTOOLS),'subtract','-a',str(whole),'-b',str(bad)]
        print(shlex.join(cmd),flush=True)
        result=subprocess.run(cmd,capture_output=True,text=True,check=True)
        z=read(StringIO(result.stdout),header=None,names=[*COLUMNS,'id'])
    assert z.start.mod(1000).eq(0).all() and z.end.mod(1000).eq(0).all() and not overlap_mask(z,masks).any()
    t=read(LONG/'intervals.tsv.gz',usecols=['gid','valid_bp'])
    assert x.gid.equals(t.gid)
    width=z.assign(length=z.end-z.start).groupby('id').length.sum().reindex(t.gid).fillna(0)
    np.testing.assert_array_equal(t.valid_bp.to_numpy(),width.to_numpy())
    print('Matched lengths',len(t),'with positive length',(width>0).sum(),'overlapping records',(counts(z,z)>1).sum())
    write(z.assign(scope='long'),TAB/'coding_long_segments.tsv.gz')
    files=[f,LONG/'intervals.tsv.gz']+[LONG/(tag+'_weights.tsv.gz') for tag in ('lab25','lab100')]
    write(pd.DataFrame([dict(path=f,hash=hash_file(f)) for f in files]),TAB/'coding_long_sources.tsv')

def normal_panel():
    info=read(TAB/'parmar_complete.tsv')
    source=read(TAB/'parmar_libraries.tsv')
    meta=source.merge(info,on=['accession','label','rep'],validate='1:1')
    assert len(meta)==4 and (meta.md5==meta.source_md5).all() and (meta.stage==meta.age).all()
    assert meta.sex.eq('male').all() and meta.groupby('stage').rep.nunique().eq(2).all()
    q=pd.DataFrame(dict(key=meta.accession,label=meta.label,rep=meta.rep,
          condition=meta.stage,role='normal',age=meta.stage,sex=meta.sex,collection=meta.collection,
          path=[RET/'parmar'/(s+'.parquet') for s in meta.accession],sha256=meta.sha,expected=meta.autosomes))
    return q.sort_values(['condition','rep']).reset_index(drop=True)

def normal_counts():
    d=normal_panel()
    sites=fq.windows()
    a=pd.DataFrame([fq.measure_file(t,sites) for t in d.itertuples()])
    assert a.key.equals(d.key)
    write(a,TAB/'fragment_depth_normal.tsv')

def roster(label):
    if label=='normal':return normal_panel()
    # Require every corresponding completion record. K4 has 4 controls and 3 mutants by design.
    x=fq.inputs(label,partial=(label=='k4')).sort_values(['condition','rep']).reset_index(drop=True)
    assert len(x)==N_LIBS[label]
    meta=read(R/'investigations/fragments/results/public_metadata.tsv').set_index('public_name').loc[x.label].reset_index()
    assert x.label.equals(meta.public_name) and meta.xml_title.str.endswith('control').equals(x.condition.eq('ctrl'))
    assert meta.tissue.eq('cerebellum').all()
    if label!='early':assert x.key.equals(meta.run_accession)
    if label=='me1':
        m=pd.read_csv(DPA/'samplesheets/K27me1_instance_peakonly.csv',encoding='utf-8-sig').sort_values(['Condition','Replicate']).reset_index(drop=True)
        assert m.Factor.eq('H3K27me1').all() and m.Condition.equals(x.condition) and m.Replicate.equals(x.rep)
        dates=m.bamReads.map(lambda k:('20'+Path(k).name[:6]))
        assert dates.equals(meta.collection_date.str.replace('-',''))
        assert meta.age.tolist()==['P63','P63','P78','P78']*2 and meta.sex.tolist()==['male','female','male','male']*2
    if label!='k4':
        assert x.groupby('condition').size().nunique()==1
        assert all(meta.groupby(x.rep)[k].nunique().eq(1).all() for k in ['collection_date','sex'])
    x=x.assign(age=meta.age,sex=meta.sex,collection=meta.collection_date)
    return x

def count_one(sample,regions,chosen):
    """Compute all four midpoint counts in one sort, then verify a subset independently."""
    print(datetime.now(timezone.utc).isoformat(),sample.key,flush=True)
    assert hash_file(sample.path)==sample.sha256
    prior=json.loads((fq.DEST/(sample.key+'.json')).read_text())
    assert sample.sha256==prior['source']
    matrix=fq.DEST/(sample.key+'.parquet')
    assert hash_file(matrix)==prior['sha256']
    earlier=pd.read_parquet(matrix,use_threads=False).set_index('landmark').loc[chosen.id]
    y=pd.read_parquet(sample.path,use_threads=False)
    assert len(y)==sample.expected and y.ch.is_monotonic_increasing
    samples=y.groupby('ch').indices
    output={m:np.zeros(len(regions),dtype='i4') for m in METHODS}
    depth={m:0 for m in METHODS}
    tests=0
    for c,index in regions.groupby('chrom').indices.items():
        v=y.iloc[samples[int(c[3:])]]
        start=v.left.to_numpy(dtype='i8')
        n=v.span.to_numpy(dtype='i8')
        assert (start[:-1]<=start[1:]).all() and (n>0).all() and np.max(start+n)<=LENGTHS[c]
        # Original left-most midpoint for even fragments. Prior definition used (left+right-1)//2.
        mid=start+(n-1)//2
        order=np.argsort(mid,kind='stable')
        g=regions.iloc[index]
        a=np.searchsorted(mid[order],g.start);b=np.searchsorted(mid[order],g.end)
        keep=v.mapq.to_numpy()>=30
        # Unique endpoints irrespective of orientation. High MAPQ is prefiltered, so keep any one.
        unique=np.zeros(len(keep),bool)
        unique[keep]=~v.loc[keep,['left','span']].duplicated().to_numpy()
        masks={'map30':keep,'unique':unique,'mono':keep&(n>=120)&(n<=220),'all':np.ones(len(mid),bool)}
        for k,mask in masks.items():
            depth[k]+=int(mask.sum())
            cumulative=np.r_[0,np.cumsum(mask[order])]
            output[k][index]=cumulative[b]-cumulative[a]
            # One direct, unsorted-predicate check for each chromosome and analysis unit.
            for key,j in g.groupby('scope').indices.items():
                row=j[len(j)//2]
                exact=((mid>=g.start.iat[row])&(mid<g.end.iat[row])&mask).sum()
                assert exact==output[k][index[row]]
                tests+=1
    for k,obs in output.items():
        assert prior[k]==depth[k] and obs.min()>=0
        np.testing.assert_array_equal(obs[regions.scope.eq('check')],earlier[k+'_local'])
        for group in ['coding','ref_clean','ref_raw']:
            assert 0<obs[regions.scope.eq(group)].sum()<=depth[k]
    return output,dict(key=sample.key,checks=tests,core_sites=len(chosen),**depth)

def execute(label):
    x=roster(label)
    allsites=read(TAB/'joint_sites_all.tsv.gz')
    assert len(allsites)==4752 and allsites.landmark.is_unique
    chosen=center_window(allsites,4001).rename(columns={'landmark':'id'})[[*COLUMNS,'id']].assign(scope='check')
    d=pd.concat([read(TAB/'coding_segments.tsv.gz'),read(TAB/'coding_long_segments.tsv.gz'),chosen],ignore_index=True)
    records=[];tables={name:{} for name in METHODS}
    for r in x.itertuples():
        out,stat=count_one(r,d,chosen)
        for k in METHODS:tables[k][r.key]=out[k]
        records.append(stat)
    depth=x.merge(pd.DataFrame(records),on='key',validate='1:1')
    assert depth.key.equals(x.key)
    report=[]
    for k in METHODS:
        y=pd.concat([d[['scope','id']],(d.end-d.start).rename('bp'),pd.DataFrame(tables[k])],axis=1)
        u=y[y.scope.ne('check')].groupby(['scope','id']).sum().reset_index()
        assert (u.bp>0).all() and (u[x.key]>=0).all().all()
        report.append(u.assign(mode=k))
    print(depth[['key','condition','rep','age','sex','collection',*METHODS,'checks']].to_string(index=False))
    write(pd.concat(report,ignore_index=True),TAB/f'coding_{label}_counts.tsv.gz')
    write(depth,TAB/f'coding_{label}_libraries.tsv')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['long','reference',*N_LIBS])
    stage=p.parse_args().action
    if stage=='long':fixed_long_intervals()
    elif stage=='reference':normal_counts()
    else:execute(stage)
