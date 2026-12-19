# investigations/sequence/em_bismark.py
"""Compare selected public control calls to an independent Bismark run on every prefix pair."""
from em_controls import *
import pysam,re


def load_bam(run):
    directory=KEEP/'bismark'/run
    file=one(directory,'*.bam')
    report=one(directory,'*report.txt')
    r=report.read_text()
    label=['Sequence pairs analysed in total','Number of paired-end alignments with a unique best hit',
           'Sequence pairs which were discarded because genomic sequence could not be extracted']
    n,aligned,rejected=[int(re.search(key+r':\s+([0-9]+)',r)[1]) for key in label]
    assert n==2_000_000
    items=[]
    with pysam.AlignmentFile(str(file),'rb') as sam:
        reads=list(sam)
        assert len(reads)==2*(aligned-rejected)
        for a,b in zip(reads[::2],reads[1::2]):
            assert a.is_read1 and b.is_read2 and a.query_name==b.query_name
            assert a.reference_name==b.reference_name and a.get_tag('XG')==b.get_tag('XG')
            assert a.query_name.startswith(run+'.')
            reverse=int(a.get_tag('XG')=='GA')
            start=min(a.reference_start,b.reference_start)
            end=max(a.reference_end,b.reference_end)
            position=sam.get_reference_length(a.reference_name)-end if reverse else start
            for i,read0 in enumerate([a,b],1):
                assert read0.query_length==151
                marks=read0.get_tag('XM')
                for offset,p in read0.get_aligned_pairs(matches_only=True):
                    if marks[offset] not in 'Zz':continue
                    call=int(marks[offset]=='Z')
                    expected=('AG' if reverse else 'TC')[call]
                    assert read0.query_sequence[offset]==expected
                    cycle=150-offset if read0.is_reverse else offset
                    loc=end-1-p if reverse else p-start
                    items.append(dict(name=a.reference_name,spot=int(a.query_name.split('.')[1]),mate=i,
                            pos0=p,cycle=cycle,retained=call,reverse=reverse,start=position,length=end-start,
                            phred=read0.query_qualities[offset],offset=loc,cg=1,dyad=p-reverse))
    z=pd.DataFrame(items)
    z=z.sort_values(['spot','mate','cycle']).reset_index(drop=True)
    unique=z.drop_duplicates('spot')
    z['duplicate']=z.spot.isin(unique.loc[unique.duplicated(KEYS),'spot'])
    meta=dict(run=run,bam=hash_file(file),log=hash_file(report),paired=aligned,at_edge=rejected,
              measured=aligned-rejected,cg_raw=len(z))
    return z,meta


def main(ids):
    scores=[];matches=[];logs=[];source=[]
    for r in roster().query('mate==1').itertuples():
        if r.run not in ids:continue
        obs,meta=load_bam(r.run)
        logs.append(meta)
        raw,_=valid_reads(r,['prefix'])
        source.append(obs.assign(run=r.run))
        for what,values in [('custom',raw),('Bismark',obs)]:
            cross=compute(keep(values),dict(run=r.run,method_name=what),'main')
            scores.append(cross[cross.cg==1])
        joincols=['name','spot','mate','cycle','pos0']
        both=raw[raw.cg==1].merge(obs,on=joincols,suffixes=['_custom','_bismark'],how='outer',indicator=True,validate='1:1')
        checks=['retained','phred','reverse']
        for k in checks:
            subset=both[both['_merge']=='both']
            assert np.array_equal(subset[k+'_custom'],subset[k+'_bismark'])
        for (nm,how),p in both.groupby(['name','_merge'],observed=True):
            matches.append(dict(run=r.run,name=nm,status=how,spots=p.spot.nunique(),raw_cg=len(p)))
    assert len(logs)==len(ids)
    assert all(x['measured']>0 for x in logs)
    for nm,t in [('calls',pd.concat(source)),('reports',pd.DataFrame(logs)),('alternative',pd.concat(scores)),
                 ('same',pd.DataFrame(matches))]:
        ext='tsv.gz' if nm=='calls' else 'tsv'
        write(t,TAB/f'bismark_{len(ids)}_{nm}.{ext}')
        if nm!='calls':print(t.to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--runs',nargs='+',default=['SRR16892995','SRR13360092'])
    main(p.parse_args().runs)
