# investigations/granule_dna/aggregate.py
"""Count compatible original-sequence calls at the independently selected dyads.

The analysis is identical for a prespecified equal sample per lane and the
full cohort. Each original cell stage and assay has one library, two lanes.
"""
from raw import *
from collections import defaultdict
from argparse import ArgumentParser
import raw

TILES=W/'retained/direction/selected'
METH=W/'retained/mixture_critique/mapped'
CHEM=[(age,chem) for age in ['P7','P21'] for chem in ['BS','OxBS']]
RULES=['main','r1','r2','earliest','latest','lane1','lane2','long','short','high_quality','last_copy']
STAGES=['first_three','first_six','all']


def roster(tag):
    use={'first_three':3,'first_six':6,'all':99}[tag]
    sample=[a for a in jobs('all') if a[1]<=DRAWS*(use-1)+1]
    if tag!='all':assert len(sample)==8*use and sum(b-a+1 for _,a,b in sample)==DRAWS*len(sample)
    files=defaultdict(list)
    refs=None
    info=[]
    for run,i,j in sorted(sample,key=lambda k:(k[0].run,k[1])):
        path=locate(run.run,i)
        p=path/'receipt.json'
        note=json.loads(p.read_text())
        if refs is None:
            refs=note['spec']['refs']
            for f in [ENGINE,MAP/'full_map.cpp',MAP/'map40.cpp',HERE/'oriented.cpp',TAB/'runs.tsv',Path(raw.__file__)]:
                assert hash_file(f)==refs[f.name]
            assert refs['mm10.fa']=='9c982cc90bf5304f642877fbd351510fe127cf9df54dcd4c576e5c2736f5c384'
        expected=dict(run=run.run,first=i,last=j,example=EXAMPLE if i==1 else 0,cmd=batch(run,i,j),archive_md5=run.md5,refs=refs)
        assert note==read_check(path,expected,hashes=False)
        assert note['qc'][0]['pairs']==j-i+1 and all(x['events']==sum(note['events'].values()) for x in note['qc'])
        info.append(dict(run=run.run,sample=run.gsm,stage=run.stage,chemical=run.channel,
              first=i,last=j,receipt=hash_file(p),**{k:note['qc'][0][k] for k in ['pairs','events','overlap','disagree','conflict','measured']}))
        files[run.stage,run.channel].append((path,run.run,note))
    assert set(files)==set(CHEM)
    for lane in files.values():assert len({r for f,r,q in lane})==2
    write(pd.DataFrame(info),TAB/f'raw_inputs_{tag}.tsv')
    print(tag,'qualified sources',len(info),sum(z['pairs'] for z in info),flush=True)
    return files


def panel(chrom):
    base=TILES/f'{chrom}.npz'
    stamp=read(DIRECTION/'results/common.tsv').set_index('chrom').loc[chrom]
    assert hash_file(base)==stamp.sha256
    with np.load(base) as t:
        site=t['pos']
        idx=t['grid']
    assert len(site)==stamp.dyads and np.all(np.diff(site)>1)
    other=METH/f'{chrom}.npz'
    assert hash_file(other)==read(R/'reviews/mixture_critique/results/mapped_files.tsv').set_index('chrom').at[chrom,'sha256']
    with np.load(other) as z:
        np.testing.assert_array_equal(z['pos10'][idx],site)
        assert list(z['ages'])==['P7','P21']
        meth=z['counts'][idx]
    assert np.all(meth[...,1]>=meth[...,0])
    return site,meth


def raw_records(paths,chrom,site):
    # Match to the target frame before deduplication, because the key
    # includes the CpG position and cannot relate two different dyads.
    keep=[];where=[];lane=[]
    copies=sorted(set(tag for f,tag,doc in paths))
    assert len(copies)==2
    for path,tag,note in paths:
        name=chrom+'.ev'
        src=path/name
        assert hash_file(src)==note['parts'][name]
        z=np.fromfile(src,dtype='<u8')
        assert len(z)==note['events'][chrom] and src.stat().st_size==8*len(z)
        pos=(z>>32).astype('i4')
        i=site.searchsorted(pos)
        ok=(i<len(site))&(site[np.minimum(len(site)-1,i)]==pos)
        keep.append(z[ok]);where.append(i[ok])
        lane.append(np.full(len(keep[-1]),copies.index(tag),'u1'))
    data=np.concatenate(keep);index=np.concatenate(where);source=np.concatenate(lane)
    np.testing.assert_array_equal(data>>32,site[index])
    return data,index,source


def count(chrom,site,source,what,methodlist,verify=False):
    z,idx,lanes=raw_records(source,chrom,site)
    key=z>>11
    strand=((z>>31)&1).astype('i4')
    calls=((z>>10)&1).astype('i4')
    mate=((z>>9)&1).astype('i4')
    block=(z>>7)&3
    length=(z>>11)&1023
    offset=(z>>21)&1023
    assert (offset<length).all() and length.min()>=74
    quality=z&127
    # First record by lane and spot. When both mates of a spot recover
    # the site the exporter puts R1 first, independent of the C/T call.
    slot=2*idx+strand
    assert (slot>=0).all() and slot.max()<len(site)*2
    out=[];counts=[]
    masks={'main':np.ones(len(z),bool),'r1':mate==0,'r2':mate==1,'lane1':lanes==0,'lane2':lanes==1,
           'long':(length>=250)&(length<=600),'short':length<250,'high_quality':quality>=30,
           'earliest':block<2,'latest':block>=2,'last_copy':np.ones(len(z),bool)}
    for method in methodlist:
        q=masks[method]
        i=np.flatnonzero(q)
        selected=~pd.Series(key[i]).duplicated(keep='last' if method=='last_copy' else 'first').to_numpy()
        ids=i[selected]
        line=np.bincount(2*slot[ids]+calls[ids],minlength=len(site)*4).reshape(len(site),2,2)
        # Output components are raw unmodified and raw retained-C counts.
        assert line.sum()==len(ids) and line[...,1].sum()==calls[ids].sum()
        if verify and method=='main':
            # Rebuild the tuple without packing, using opposite mapping
            # direction to recover the biological orientation of the start.
            got=np.zeros_like(line)
            seen=set()
            for k,value in enumerate(z):
                v=int(value)
                position=v>>32
                s=(v>>31)&1
                dist=(v>>21)&1023
                span=(v>>11)&1023
                left=position-dist if s==0 else LENGTHS[chrom]-position-2-dist
                code=position,s,left,left+span
                if code in seen:continue
                seen.add(code)
                got[idx[k],s,(v>>10)&1]+=1
            np.testing.assert_array_equal(line,got)
            assert (len(seen)==len(ids))
        n=line.sum(-1)
        assert n.max()<65536
        counts.append(dict(chrom=chrom,stage=what[0],chem=what[1],rule=method,all_target_events=len(z),
          selected_raw=int(q.sum()),unique_calls=len(ids),retained=int(line[...,1].sum()),
          plus=n[:,0].sum(),minus=n[:,1].sum(),measured=(n.max(1)>0).sum(),paired=(n.min(1)>0).sum(),
          max_depth=int(n.max()),sites=len(n)))
        out.append(line.astype('<u2'))
    return np.stack(out),counts


def run(tag):
    files=roster(tag)
    d=KEEP/'panels'/tag
    d.mkdir(exist_ok=True,parents=True)
    ledger=[];allchecks=[]
    signature=dict(engine=hash_file(Path(__file__)),roster=hash_file(TAB/f'raw_inputs_{tag}.tsv'),
                   grid=hash_file(DIRECTION/'results/common.tsv'),rules=RULES)
    for chrom in AUTO:
        out=d/(chrom+'.npz')
        receipt=d/(chrom+'.json')
        if receipt.exists():
            note=json.loads(receipt.read_text())
            assert signature==note['inputs'] and hash_file(out)==note['product']['sha256']
            ledger.append(note['product']);allchecks.extend(note['details'])
            print('verified previous',tag,chrom,flush=True)
            continue
        t=time.monotonic()
        site,meth=panel(chrom)
        conv=[];rows=[]
        for gene in CHEM:
            mat,summary=count(chrom,site,files[gene],gene,RULES,verify=chrom=='chr19')
            conv.append(mat)
            rows+=summary
        counts=np.stack(conv,axis=2)
        assert counts.shape==(len(RULES),len(site),4,2,2)
        np.savez_compressed(out,counts=counts,site=site,meth=meth,rules=RULES,levels=CHEM)
        with np.load(out) as z:np.testing.assert_array_equal(z['counts'],counts)
        product=dict(chrom=chrom,size=out.stat().st_size,sha256=hash_file(out),sites=len(site),raw=signature['roster'])
        note=dict(inputs=signature,product=product,details=rows)
        f=receipt.with_suffix('.partial')
        f.write_text(json.dumps(note,default=int));f.replace(receipt)
        print(tag,chrom,product['sites'],product['size'],round(time.monotonic()-t,1),flush=True)
        ledger.append(product);allchecks.extend(rows)
    write(pd.DataFrame(ledger),TAB/f'counts_{tag}.tsv')
    data=pd.DataFrame(allchecks)
    write(data,TAB/f'support_{tag}.tsv')
    print(data.groupby(['stage','chem','rule'])[['unique_calls','retained','measured','paired']].sum().to_string(),flush=True)


if __name__=='__main__':
    opt=ArgumentParser()
    opt.add_argument('tag',choices=STAGES)
    run(opt.parse_args().tag)
