# investigations/evoc_support/support_ledger.py
"""Audit cohort-wide missingness of CpG measurements at reference patch alignments."""
from patches import *
import sys
from time import monotonic
sys.path.insert(0,str(R/'investigations/acquisition'))
import tiles
from pack_wgbs import TARGET,SAMPLES

FIELDS=['P12_calls','adult_calls','P12_ten','adult_ten','all_pools','seen_one','seen3','strong','quant_total',
        'pilot_measured','pilot_all','pilot_calls','pilot_ctrl','pilot_mut']
FLAGS=['fix','alternate','strain','duplication','fix_block','long_fix_block']


def data():
    meta=read(TAB/'source_files.tsv')
    for row in meta.itertuples():assert hash_file(RAW/row.name)==row.sha256
    ranges=[];parts=[]
    for cat,name in zip(CATEGORIES,TABLES):
        columns=[t.split(chr(96))[1] for t in (RAW/(name+'.sql')).read_text().splitlines() if t.startswith('  '+chr(96))]
        if cat=='duplication':
            assert columns[:4]==['bin','chrom','chromStart','chromEnd']
            z=read(RAW/(name+'.txt.gz'),header=None,usecols=[1,2,3])
            z.columns=COLUMNS
            ranges.append(z[z.chrom.isin(AUTO)].assign(category=cat))
            continue
        assert columns[-3:]==['blockSizes','qStarts','tStarts']
        t=read(RAW/(name+'.txt.gz'),header=None,names=columns)
        x=t[t.tName.isin(AUTO)].copy()
        assert x.qName.isin(AUTO).sum()==0 and (x.tSize==x.tName.map(LENGTHS)).all()
        print(cat,'autosomally aligned',len(x),'sequences',x.qName.nunique(),flush=True)
        for i,row in x.iterrows():
            aligned=row.matches+row.repMatches+row.misMatches+row.nCount
            start=np.fromstring(row.tStarts.strip(','),dtype='i8',sep=',')
            width=np.fromstring(row.blockSizes.strip(','),dtype='i8',sep=',')
            assert len(start)==len(width)==row.blockCount and width.sum()==aligned and width.min()>0
            assert start.min()==row.tStart and (start+width).max()==row.tEnd
            if cat=='fix':
                item=pd.DataFrame(dict(chrom=row.tName,start=start,end=start+width,alt=row.qName,category='fix_block'))
                parts.append(item)
        frame=pd.DataFrame(dict(chrom=x.tName,start=x.tStart,end=x.tEnd,alt=x.qName,category=cat,
                           matched=x.matches+x.repMatches,mismatch=x.misMatches,blocks=x.blockCount))
        ranges.append(frame)
    y=pd.concat(parts,ignore_index=True)
    long=y[y.end-y.start>=10000].assign(category='long_fix_block')
    table=pd.concat([*ranges,y,long],ignore_index=True)
    write(table[table.category.isin(['fix','alternate','strain'])],TAB/'patch_placements.tsv')
    return table


def panels():
    genes=read(OUT/'genes.tsv.gz')
    genes=genes[genes.gene_type=='protein_coding']
    items=[genes[COLUMNS+['name','ensembl','clean','in_evoC']].assign(section='gene')]
    for label in ['ub','ac','atac','ring','me3']:
        x=read(OUT/(label+'.tsv.gz'))
        items.append(x[COLUMNS+['direction','center','clean','source_row']].assign(section=label))
    return pd.concat(items,ignore_index=True)


def intervals(c,df,flag,rows,loc):
    subset=df[df.chrom==c].copy()
    left=loc.searchsorted(subset.start)
    right=loc.searchsorted(subset.end)
    subset['nref']=right-left
    for i,field in enumerate(FIELDS):
        a=np.r_[0,np.cumsum(rows[:,i],dtype='i8')]
        subset[field]=a[right]-a[left]
    for key,ok in flag.items():
        a=np.r_[0,np.cumsum(ok,dtype='i8')]
        subset[key+'_n']=a[right]-a[left]
    return subset


def missing_segments(c,pos,keep):
    # A run is defined by consecutive reference dyads with no library reaching
    # 3 calls. Its base span runs from the first C through the last G.
    valid=np.r_[-1,np.flatnonzero(keep),len(pos)]
    jj=np.flatnonzero(np.diff(valid)>=101)
    if not len(jj):return pd.DataFrame(columns=COLUMNS+['n','overlap_gap'])
    t=pd.DataFrame(dict(chrom=c,start=pos[valid[jj]+1],end=pos[valid[jj+1]-1]+2,n=valid[jj+1]-valid[jj]-1))
    t=t[(t.end-t.start)>=20000].copy()
    t['overlap_gap']=overlap_mask(t,bed(tiles.GAP))
    return t


def metrics(c):
    source=read(tiles.TAB/'tiles.tsv').set_index('chrom').loc[c]
    assert hash_file(C/f'{c}.npz')==source.grid
    with np.load(C/f'{c}.npz') as z:
        ref=z['pos']
    counts=[]
    reads=np.zeros(len(ref),'i8')
    for stage in ['P12','adult']:
        assert hash_file(tiles.COUNT_PATH/stage/(c+'.npz'))==source[stage.lower()]
        pos,v=tiles.count_matrix(stage,c)
        assert np.array_equal(pos,ref)
        counts.append(v[:,:,2].astype('i4')+v[:,:,3])
        reads+=v[:,:,4].sum(1)
        del v
    d=np.hstack(counts)
    assert np.all(reads>=d.sum(1))
    with np.load(TARGET/(c+'.npz')) as z:
        assert z['samples'].tolist()==SAMPLES
        np.testing.assert_array_equal(z['pos'],ref)
        wg=z['counts'].sum(2)
    assert SAMPLES==['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
    largest=d.max(1)
    result=np.column_stack([d[:,:8].sum(1),d[:,8:].sum(1),d[:,:8].sum(1)>=80,d[:,8:].sum(1)>=80,
             d.min(1)>0,largest>0,largest>=3,d.min(1)>=5,reads,wg.max(1)>0,wg.min(1)>0,wg.sum(1),
             wg[:,:2].sum(1),wg[:,2:].sum(1)])
    assert result.shape==(len(ref),len(FIELDS))
    return ref,result,d,wg


def run(c,annotations,other):
    pos,z,d,wg=metrics(c)
    flags={}
    for name in FLAGS:
        a=annotations[(annotations.chrom==c)&(annotations.category==name)]
        flags[name]=overlaps(pos,pos+1,a.start,a.end)
    regions=annotations[(annotations.chrom==c)&annotations.category.isin(['fix','alternate'])].copy()
    regions['section']=regions.category
    pads=[]
    for size in [10000,50000]:
        for direction in ['left','right']:
            a=regions.copy()
            if direction=='left':a['end']=a.start;a['start']=np.maximum(0,a.start-size)
            else:a['start']=a.end;a['end']=np.minimum(LENGTHS[c],a.end+size)
            a['section']=direction+str(size)
            pads.append(a)
    missing=missing_segments(c,pos,z[:,FIELDS.index('seen3')].astype(bool))
    missing['section']='missing'
    sel=pd.concat([regions,*pads,missing,other[other.chrom==c]],ignore_index=True)
    batch=intervals(c,sel,flags,z,pos)
    m=batch[batch.section=='missing']
    assert np.array_equal(m.nref,m.n) and m.seen3.sum()==0
    special=batch[batch.section.isin(['fix','alternate','missing','left10000','right10000',
                                      'left50000','right50000'])|(batch.section.eq('gene')&batch.fix_n.gt(0))]
    i=np.searchsorted(pos,special.start);j=np.searchsorted(pos,special.end)
    values=np.column_stack([d,wg])
    cum=np.empty((len(pos)+1,len(tiles.BIO)+len(SAMPLES)),'i8')
    cum[0]=0;np.cumsum(values,axis=0,out=cum[1:])
    counts=pd.DataFrame(cum[j]-cum[i],columns=list(tiles.BIO.sample_id)+SAMPLES)
    details=pd.concat([special[['section','chrom','start','end','name','alt','nref']].reset_index(drop=True),counts],axis=1)
    np.testing.assert_array_equal(details[tiles.BIO.sample_id].sum(1),special.P12_calls.values+special.adult_calls.values)
    np.testing.assert_array_equal(details[SAMPLES].sum(1),special.pilot_calls)
    flags['no_patch']=~(flags['fix']|flags['alternate']|flags['strain'])
    flags['neither']=flags['no_patch']&~flags['duplication']
    flags['unplaced_or_alt']=flags['alternate']|flags['strain']
    flags['other']=~flags['fix']
    flags['all']=np.ones(len(pos),bool)
    rows=[]
    for name,in_set in flags.items():
        h=z[in_set]
        rows.append(dict(chrom=c,category=name,nref=int(in_set.sum()),**dict(zip(FIELDS,h.sum(0)))))
    return batch,details,rows


def main():
    KEEP.mkdir(exist_ok=True)
    ref=data()
    targets=panels()
    frames=[];counted=[];summary=[]
    code=hash_file(Path(__file__))
    for c in AUTO:
        time=monotonic()
        folder=KEEP/c;folder.mkdir(exist_ok=True)
        index=folder/'complete.json'
        names=[folder/f'{x}.parquet' for x in ['overview','details','sets']]
        if index.exists():
            stamp=json.loads(index.read_text())
            assert stamp['code']==code and stamp['input']==hash_file(TAB/'source_files.tsv')
            assert stamp['files']==[hash_file(f) for f in names]
            a,b,t=[pd.read_parquet(f,use_threads=False) for f in names]
        else:
            a,b,rows=run(c,ref,targets)
            t=pd.DataFrame(rows)
            for x,f in zip([a,b,t],names):x.to_parquet(f,compression='zstd',index=False)
            stamp=dict(code=code,input=hash_file(TAB/'source_files.tsv'),files=[hash_file(f) for f in names])
            tmp=index.with_suffix('.part');tmp.write_text(json.dumps(stamp,indent=2));tmp.replace(index)
        frames.append(a);counted.append(b);summary.append(t)
        print(c,'n_missing',(a.section=='missing').sum(),round(monotonic()-time,1),flush=True)
    t=pd.concat(summary,ignore_index=True)
    write(t,TAB/'by_chrom.tsv')
    s=t.groupby('category').sum(numeric_only=True).reset_index()
    assert s.loc[s.category=='all','nref'].item()==20383623
    write(s,TAB/'overview.tsv')
    print(s[['category','nref','all_pools','seen3','pilot_measured','pilot_calls']].to_string(index=False))
    x=pd.concat(frames,ignore_index=True)
    main=x[x.section.isin(['fix','alternate','left10000','right10000','left50000','right50000'])]
    write(main,TAB/'patches.tsv.gz')
    write(x[x.section=='missing'],TAB/'long_gaps.tsv')
    write(pd.concat(counted,ignore_index=True),TAB/'per_library.tsv.gz')
    w=x[x.section.isin(['gene','ub','ac','atac','ring','me3'])].copy()
    f=KEEP/'intervals.parquet'
    w.to_parquet(f,compression='zstd',index=False)
    write(w[(w.fix_n>0)|(w.alternate_n>0)],TAB/'patch_features.tsv.gz')
    print('full interval ledger',len(w),hash_file(f))


if __name__=='__main__':main()
