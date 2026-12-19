# investigations/cerebellar_dnmt/raw_summary.py
"""Filter stress tests on the same aligned raw fragments, with fresh matching to all lab windows."""
from measure import units, packet, estimates, matrix
from extract import inputs, tags_and_coverage, pop, matches
from study import *
from collections import defaultdict
import pysam
from common import FA

FILTERS={'none':4,'run3':3,'any3':2,'any1':1}
ARMS=['gain','stable','gain_KR','gain_Aclow','loss']
LEVELS=['T','A','A_centered','A_net','A21','A21_net','aligned','opposed']


def read_calls():
    files=read(OUT/'raw_outputs.tsv').set_index('run')
    meta=read(OUT/'raw_inputs.tsv').query('mate==1')
    assert meta.gsm.tolist()==read(UP/'gabel_inputs.tsv').gsm.iloc[:4].tolist()
    observed=[]
    for j,row in enumerate(meta.itertuples()):
        path=SCRATCH/(row.run+'_cg.tsv.gz')
        verify=files.loc[row.run]
        assert hash_file(path)==verify.sha256
        a=read(path,dtype={'chrom':'category','pos':'i4','strand':'i1','m':'i1','filter':'i1','fragment':'i4'})
        assert len(a)==verify.calls
        assert a.strand.isin([0,1]).all() and a.m.isin([0,1]).all() and a['filter'].isin(range(4)).all()
        assert not a.duplicated(['fragment','pos']).any()
        assert a.groupby('fragment')['filter'].nunique().max()==1
        qc=read(OUT/'raw_qc.tsv').query('run==@row.run').set_index('filter')
        grouped=a.groupby('filter').m.agg(['size','sum']).reindex(qc.index,fill_value=0)
        np.testing.assert_array_equal(grouped,qc[['cg','mcg']])
        print(row.run,'calls',len(a),'autosomal',a.chrom.isin(AUTO).sum())
        observed.append({c:v for c,v in a.groupby('chrom',observed=True) if c in AUTO})
    return observed


def align(c,records,rows,source,stamps):
    mapped=[]
    with pysam.FastaFile(str(FA)) as fasta:
        seq=np.frombuffer(fasta.fetch(c).upper().encode(),dtype='u1')
    for j,r in enumerate(records):
        v=r[c]
        raw=v.pos.to_numpy()
        assert np.all(seq[raw]==ord('C')) and np.all(seq[raw+1]==ord('G'))
        # rows contains the exact autosomal CpGs on the complete laboratory panel,
        # regardless of coverage in any public data.
        ix=np.searchsorted(rows,raw)
        use=(ix<len(rows))&(rows[np.minimum(ix,len(rows)-1)]==raw)
        a=v.loc[use]
        pos,indices=np.unique(ix[use],return_inverse=True)
        mat=np.zeros((len(pos),2,4,2),dtype='i4')
        cell=(indices,a.strand.to_numpy(),a['filter'].to_numpy())
        np.add.at(mat[:,:,:,0],cell,a.m.to_numpy())
        np.add.at(mat[:,:,:,1],cell,1)
        assert mat[:,:,:,1].sum()==len(a) and mat[:,:,:,0].sum()==a.m.sum()
        released=source[:,j]
        for label,cut in FILTERS.items():
            raw=mat[:,:,:cut].sum(axis=2)
            a=raw[:,:,1]>0
            b=released[pos,:,1]>0
            both=(raw[:,:,1]==1)&(released[pos,:,1]==1)
            stamps.append(dict(sample=LIBS[j],filter=label,chrom=c,raw=int(a.sum()),geo=int((released[:,:,1]>0).sum()),
                        shared=int((a&b).sum()),unit_both=int(both.sum()),
                        agree=int((both&(raw[:,:,0]==released[pos,:,0])).sum())))
        mapped.append((pos,mat))
    return mapped


def cells(chrom,d,tensor,sample,delta,stats,removed):
    x=matrix(d,delta)
    h=rates(d['he']).mean(1)
    known=np.isfinite(h).all(1)
    for name,cut in FILTERS.items():
        mat=tensor[:,:,:cut].sum(axis=2)
        n=mat[:,:,1]
        val=rates(mat)
        anysite=n.max(1)>0
        flagged=tensor[:,:,cut:,1].sum(axis=(1,2))
        for group,screen,flag in groups(d):
            if group not in ARMS:continue
            removed.append(dict(filter=name,group=group,screen=screen,sample=sample,chrom=chrom,
                       starting_dyads=int(flag.sum()),touched=int((flag&(flagged>0)).sum()),
                       absent=int((flag&~anysite).sum()),removed_calls=int(flagged[flag].sum()),
                       remaining_calls=int(n[flag].sum())))
        for mode,sel in [('observed',anysite),('He',anysite&known),('paired',n.min(1)>0)]:
            ref=h if mode=='He' else None
            _,_,q=units(mode,sample,sel,d,val,n,x,ref,mat[:,:,0])
            for group,screen,flag in groups(q):
                if group not in ARMS or (mode!='observed' and group not in ['gain','stable']):continue
                stats[name,mode,group,sample,screen].append(packet(q,mode,flag))


def report(stats,removed,stamps):
    change=pd.DataFrame(removed).drop(columns='chrom').groupby(['filter','group','screen','sample'],as_index=False).sum()
    change['bound_pp']=100*change.touched/change.starting_dyads
    write(change,OUT/'filter_impact.tsv')
    qc=pd.DataFrame(stamps).drop(columns='chrom').groupby(['sample','filter'],as_index=False).sum()
    qc['agreement']=qc.agree/qc.unit_both
    write(qc,OUT/'release_overlap.tsv')
    print(qc.round(4).to_string(index=False))
    values=defaultdict(dict)
    support=[]
    for (name,mode,group,sample,screen),items in stats.items():
        z=omissions(np.stack(items))
        obs,denoms=estimates(z,mode)
        support.append(dict(filter=name,mode=mode,group=group,sample=sample,screen=screen,**denoms))
        for metric,stat in obs.items():
            if metric in LEVELS:values[name,mode,group,sample,metric][screen]=stat
    write(pd.DataFrame(support),OUT/'raw_support.tsv.gz',float_format='%.10g')
    info={k:np.stack([v[s] for s in SCREENS]) for k,v in values.items() if len(v)==4}
    for name,mode,group,metric in sorted({(f,m,g,r) for f,m,g,_,r in info}):
        keys=[(name,mode,group,sample,metric) for sample in LIBS[:4]]
        if all(k in info for k in keys):
            a,b,c,d=[info[k] for k in keys]
            for sample,v in [('control',(a+b)/2),('deletion',(c+d)/2),('difference',(c+d-a-b)/2)]:
                info[name,mode,group,sample,metric]=v
    records=[]
    for key,data in sorted(info.items()):
        name,mode,group,sample,metric=key
        header=dict(mode=mode,group=group,sample=sample,metric=metric)
        records.append(dict(filter=name,**header,**summary(data)))
        if name!='none':
            records.append(dict(filter=name+'_minus_none',**header,**summary(data-info[('none',*key[1:])])))
    result=pd.DataFrame(records)
    write(result,OUT/'raw_effects.tsv.gz',float_format='%.10g')
    print(result.query("sample=='difference' and group=='gain' and ((mode=='observed' and metric=='T') or "
                       "(mode=='He' and metric in ['A_net','A21_net']) or (mode=='paired' and metric=='A'))"
                       ).round(4).to_string(index=False))


def main():
    paths=inputs()
    sparse=read_calls()
    frames=pop.regions()
    delta,_=score_table()
    stats=defaultdict(list)
    stamps=[];removed=[];coverage=[]
    for c in AUTO:
        x,masks,pos,sub,reg,word,near,_=pop.prepare(c,frames)
        exact=matches(c)[sub]
        codes,cov=tags_and_coverage(x,masks,reg,exact)
        coverage.extend(cov)
        ix=sub[exact]
        rows=pos[ix]
        d=dict(pos=rows,tags=codes[exact],code=word[exact],near=near[exact])
        def calls(path):
            with np.load(path) as f:return f[c][ix]
        d['he']=np.stack([calls(path) for path in paths[5:]],axis=1)
        source=np.stack([calls(path) for path in paths[:4]],axis=1)
        for j,(i,mat) in enumerate(align(c,sparse,rows,source,stamps)):
            cells(c,{k:v[i] for k,v in d.items()},mat,LIBS[j],delta,stats,removed)
        print(c,'raw data matched')
    support=pd.DataFrame(coverage).groupby(['group','screen'],sort=False,as_index=False)[['windows','grid','exact']].sum()
    pd.testing.assert_frame_equal(support,read(OUT/'eligible.tsv',dtype={'screen':str}))
    report(stats,removed,stamps)


if __name__=='__main__':main()
