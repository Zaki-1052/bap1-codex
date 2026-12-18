# investigations/counts/audit.py
"""Compare the adult quant export with the older fraction tracks before any analysis on counts."""
from pack_counts import *
import json,pysam,zipfile

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
AD=DEST/'adult'
SUFFIX=['num_mC','num_hmC','num_modC','num_C','num_total']


def evidence(folder,samples):
    command=json.loads((R/'manifests/adult_quant_command.json').read_text())
    assert command['modality_version']=='1.0.0'
    recorded={Path(f).name for f in command['output_files']}
    assert recorded=={get_input(folder,sid).name for sid in samples}
    assert len(samples)==8
    provenance=[]
    for sid in samples:
        file=get_input(folder,sid)
        with gzip.open(file,'rt') as h:assert h.readline().strip()==H
        assert len(list(TEMP.glob(sid+'_chr*.npy')))==19
        row=dict(sample_id=sid,path=str(file),size=file.stat().st_size,sha256=hash_file(file))
        assert f"{sid} {row['size']} {row['sha256']}" in (R/'logs/adult_exact_export.log').read_text()
        index=Path(str(file)+'.tbi')
        row['tabix_sha256']=hash_file(index)
        provenance.append(row)
    write(pd.DataFrame(provenance),TAB/'sources.tsv')


def summarize_region(pos,a,b):
    # Compare shared 16-track support against the exact values for the same chromosome.
    old=(a>=0).all(axis=(1,2))
    depth=b[:,:,2]+b[:,:,3]
    new=(depth>0).all(axis=1)
    t=old&new
    raw=b[t,:,:2]/depth[t,:,None]
    before=a[t,8:]/1000
    err=(raw-before)
    shifts=(err[:,4:].mean(axis=1)-err[:,:4].mean(axis=1))*100
    return dict(grid=len(pos),old_all=int(old.sum()),adult_new=int(new.sum()),both=int(t.sum()),
                absent_adult_new=int((old&~new).sum()),mc_shift_sum=shifts[:,0].sum(),hmc_shift_sum=shifts[:,1].sum(),
                mc_abs_sum=np.abs(shifts[:,0]).sum(),hmc_abs_sum=np.abs(shifts[:,1]).sum(),
                mc_shift_gt_1=(np.abs(shifts[:,0])>1).sum(),hmc_shift_gt_1=(np.abs(shifts[:,1])>1).sum())


def check_random(file,chrom,pos,arr,where,rng):
    # The original tbi describes one-based positions under the indicated contig label.
    sample=rng.choice(len(pos),10,replace=False)
    if len(where):sample=np.r_[sample,rng.choice(where,min(10,len(where)),replace=False)]
    with pysam.TabixFile(str(file)) as b:
        key=chrom[3:]
        assert key in b.contigs
        for idx in sample:
            x=int(pos[idx])
            actual=[]
            # A small buffer makes the test agnostic to tbi BED vs one-based indexing flags.
            for raw in b.fetch(key,x-3,x+4):
                p=raw.split('\t')
                if int(p[1])==x+1:
                    assert p[0]==key and p[7]=='.'
                    actual.append(list(map(int,[p[i] for i in [3,4,2,5,6]])))
            assert len(actual)<=1
            if not actual:assert not arr[idx].any()
            else:np.testing.assert_array_equal(actual[0],arr[idx])
    return len(sample)


def measure(folder,samples,chrom):
    with np.load(C/f'{chrom}.npz') as old:
        pos=old['pos']
        rates=old['rates']
        assert old['sample_id'][8:].tolist()==samples
    rng=np.random.default_rng(53202+int(chrom[3:]))
    raw=np.zeros((len(pos),8,5),np.int32)
    rows=[];different=[]
    for j,sid in enumerate(samples):
        v=np.load(TEMP/f'{sid}_{chrom}.npy',allow_pickle=False)
        assert v.shape[1]==6 and (np.diff(v[:,0])>0).all() and (v[:,1:]>=0).all()
        idx=np.searchsorted(pos,v[:,0]-1)
        assert np.array_equal(pos[idx],v[:,0]-1)
        raw[idx,j]=v[:,1:]
        a=raw[:,j]
        m,h,s,c,total=a.T
        n=s+c
        assert (s>=m+h).all() and (n<=total).all()
        valid=rates[:,j+8,0]>=0
        assert np.array_equal(valid,rates[:,j+8,1]>=0)
        covered=n>0
        overlap=covered&valid
        score=rates[overlap,j+8]/1000
        expected=a[overlap,:2]/n[overlap,None]
        e=np.abs(score-expected)
        differ=np.any(e>.000501,axis=1)
        bad=(valid!=covered)
        bad[overlap]=differ
        out=np.flatnonzero(bad)
        f=pd.DataFrame(a[out],columns=SUFFIX)
        f[['old_milli_mc','old_milli_hmc']]=rates[out,j+8]
        different.append(f.assign(pos=pos[out],chrom=chrom,sample_id=sid))
        count=check_random(get_input(folder,sid),chrom,pos,a,out,rng)
        rows.append(dict(chrom=chrom,sample_id=sid,n_ref=len(pos),n_recorded=len(v),n_old=valid.sum(),
                     n_new=covered.sum(),n_both=overlap.sum(),new_only=(covered&~valid).sum(),
                     old_only=(valid&~covered).sum(),either_fraction=differ.sum(),mc_disagree=(e[:,0]>.000501).sum(),
                     hmc_disagree=(e[:,1]>.000501).sum(),mc_max=e[:,0].max(),hmc_max=e[:,1].max(),
                     depth1_count_only=(covered&~valid&(n==1)).sum(),mc=m.sum(),hmc=h.sum(),mod=s.sum(),
                     unknown=(s-h-m).sum(),unmodified=c.sum(),other=(total-n).sum(),total=total.sum(),
                     mc_mad=e[:,0].mean(),hmc_mad=e[:,1].mean(),n_tabix=count,
                     r_mc=np.corrcoef(score[:,0],expected[:,0])[0,1],r_hmc=np.corrcoef(score[:,1],expected[:,1])[0,1]))
        if bad.mean()>.01:raise ValueError(('unexpected discrepancy',chrom,sid,rows[-1]))
    shift=summarize_region(pos,rates,raw)
    f=AD/f'{chrom}.npz'
    if not f.is_file() or not zipfile.is_zipfile(f):
        if f.exists():print('replace incomplete archive',f,f.stat().st_size,hash_file(f),flush=True)
        t=f.with_suffix('.partial')
        with zipfile.ZipFile(t,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=1) as store:
            for name,array in [('raw',raw),('sample_id',np.asarray(samples)),('fields',np.asarray(SUFFIX))]:
                with store.open(name+'.npy','w') as handle:np.save(handle,array,allow_pickle=False)
        with np.load(t) as tmp:np.testing.assert_array_equal(tmp['raw'],raw)
        t.replace(f)
    with np.load(f) as tmp:
        np.testing.assert_array_equal(tmp['raw'],raw)
        assert tmp['sample_id'].tolist()==samples and tmp['fields'].tolist()==SUFFIX
    print(chrom,'counts on shared sites',shift['both'],'lost',shift['absent_adult_new'],'different',
          [int(r['either_fraction']) for r in rows],flush=True)
    return pd.DataFrame(rows),pd.concat(different,ignore_index=True),dict(chrom=chrom,**shift,sha256=hash_file(f))


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--folder',type=Path,default=P/'quant_CG_adult')
    args=p.parse_args()
    reference_info=qc_samples().query("stage=='adult'").set_index('sample_id')
    samples=reference_info.index.to_list()
    AD.mkdir(parents=True,exist_ok=True)
    evidence(args.folder,samples)
    z=[]
    for c in AUTO:
        stage=AD/(c+'_qc')
        stage.mkdir(exist_ok=True)
        info=stage/'check.json'
        f=AD/(c+'.npz')
        status=stage/'overview.tsv'
        bad=stage/'different.tsv.gz'
        signature=hash_file(TAB/'sources.tsv')+hash_file(Path(__file__))
        if info.is_file():
            cached=json.loads(info.read_text())
            # First completed all-chromosome calculation has identical measure()
            # and input readers. Its final *summary* stopped at a shadowed name.
            legacy=hash_file(TAB/'sources.tsv')+'0cadf4bfbd3b1596e7043511d2c43079fa9430f8402ef8ca9a8ee4ae3f89e361'
            assert cached['signature'] in {signature,legacy} and cached['sha256']==hash_file(f)
            assert cached['qc']==hash_file(status) and cached['detail']==hash_file(bad)
            print('verified committed block',c,flush=True)
        else:
            a,b,cached=measure(args.folder,samples,c)
            write(a,status,float_format='%.16g')
            write(b,bad)
            cached.update(signature=signature,qc=hash_file(status),detail=hash_file(bad))
            t=info.with_suffix('.partial')
            t.write_text(json.dumps(cached,indent=2,default=int))
            t.replace(info)
        z.append((read(status),read(bad),{k:v for k,v in cached.items() if k not in ['signature','qc','detail']}))
    d=pd.concat([a for a,_,_ in z],ignore_index=True)
    bad=pd.concat([a for _,a,_ in z],ignore_index=True)
    changed=pd.DataFrame([a for _,_,a in z])
    write(d,TAB/'comparisons_by_chr.tsv')
    write(bad,TAB/'fraction_mismatch.tsv.gz')
    write(changed,TAB/'aligned.tsv')
    totals=d.groupby('sample_id').sum(numeric_only=True).drop(columns=['mc_max','hmc_max','mc_mad','hmc_mad','r_mc','r_hmc'])
    assert (totals.either_fraction+totals.new_only+totals.old_only).sum()==len(bad)
    for mark,lookup in [('mc','mc'),('hmc','hmc'),('mod','modc'),('unknown',None)]:
        value=100*totals[mark]/(totals['mod']+totals.unmodified)
        totals[mark+'_pct']=value
        if lookup:
            original=reference_info['modality_summary_cg_autosomes_'+lookup]
            totals[mark+'_vendor']=original
            totals[mark+'_diff']=value-original
    write(totals.reset_index(),TAB/'summaries.tsv')
    print(totals[['n_old','n_new','old_only','new_only','either_fraction','mc_pct','mc_diff','hmc_pct','hmc_diff','mod_diff','unknown_pct']].to_string())
    print(changed.sum(numeric_only=True))
    print(d[['r_mc','r_hmc','mc_mad','hmc_mad']].agg(['min','max']))


if __name__=='__main__':main()
