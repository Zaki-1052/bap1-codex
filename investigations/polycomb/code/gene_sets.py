# investigations/polycomb/code/gene_sets.py
"""Identify the unit of the three historical H3K27me1 analyses, including Supplementary Fig. S5."""
from anchors import *
from regions import genes
import subprocess, re
from collections import defaultdict

RAW=DPA/'K27me1_genebodies'
BEDS=DPA/'consensus_peaksets'
PREFIX='K27me1_genebodies_Bap1'
PATH={k:RAW/(PREFIX+s)/(PREFIX+s+'_diffbind_results.txt') for k,s in zip(['initial','v2','v3'],['','_v2','_v3'])}
SOURCES=dict(original=BEDS/'mm10_genebodies.bed',curated=BEDS/'mm10_genebodies_refseqcur.bed',
             third=BEDS/'mm10_genebodies_v3.bed',coding=G/'UCSC-protein_coding_genes.bed')
FIGURE=one(M/'figs/ai','*K27me1*.ai')
MAJOR=AUTO+['chrX','chrY','chrM']

def source(path):
    x=read(path,header=None,usecols=[0,1,2,3,5],names=[*COLUMNS,'transcript','strand'])
    assert x.start.lt(x.end).all() and x.strand.isin(['-','+']).all()
    x['prefix']=x.transcript.str.split('_').str[0]
    assert x.prefix.isin(['NM','NR','NP']).all()
    return x

def components(a,gap):
    # The BED integers are retained exactly for this comparison. Check three conventions for union.
    y=a.sort_values(COLUMNS).reset_index(drop=True)
    prev=y.groupby('chrom').end.cummax().shift(1)
    cut=y.chrom.ne(y.chrom.shift(1))|y.start.gt(prev+gap)
    y['component']=cut.cumsum()
    for tag in ('NM','NR','NP'):y[tag]=y.prefix.eq(tag)
    d=y.groupby('component').agg(chrom=('chrom','first'),start=('start','min'),end=('end','max'),
                       NM=('NM','sum'),NR=('NR','sum'),NP=('NP','sum'),n_strand=('strand','nunique'),
                       n_tx=('transcript','size'),n_unique=('transcript','nunique'))
    d['span']=d.end-d.start
    d['nr_only']=d.n_tx.eq(d.NR)
    d['mixed_NM_NR']=d.NM.gt(0)&d.NR.gt(0)
    d['two_strands']=d.n_strand.gt(1)
    d['multi_tx']=d.n_unique.gt(1)
    present=y.assign(transcript_id=y.transcript+'('+y.strand+')').groupby('component').transcript_id.agg(','.join)
    d['members']=present
    assert (d.NM+d.NR+d.NP).eq(d.n_tx).all()
    return d.reset_index(drop=True)

def labels(x):
    y=read(x).rename(columns={'seqnames':'chrom'})
    assert y.width.eq(y.end-y.start+1).all() and y.chrom.str.startswith("chr").all()
    print(x.name,"outside primary assembly chromosomes",(~y.chrom.isin(MAJOR)).sum(),flush=True)
    assert not y.duplicated(COLUMNS).any()
    flag=y.FDR.lt(.05)
    assert y.loc[flag,'Fold'].mul(y.Conc_mut-y.Conc_ctrl).loc[flag].gt(0).all()
    y['up']=flag&y.Fold.gt(0)
    y['down']=flag&y.Fold.lt(0)
    return y

def compare():
    paths={**{f'dpa_{k}':v for k,v in PATH.items()},**SOURCES,'figS5':FIGURE,
           'unpublished':PATHS['paper'],'samples':DPA/'samplesheets/K27me1_instance_peakonly.csv',
           'script_candidate':DPA/'diffbind_peaklist_summits_false.R'}
    write(pd.DataFrame([dict(label=k,path=f,sha=hash_file(f),size=f.stat().st_size) for k,f in paths.items()]),TAB/'h3k27me1_sources.tsv')
    text=subprocess.run(['pdftotext','-layout',str(FIGURE),'-'],capture_output=True,check=True).stdout.decode('utf-8')
    paper=PATHS['paper'].read_text()
    for phrase in ['20519 protein coding genes','344 sig down','458 sig up']:assert phrase in text
    print('S5 B matched 20519 total, 344 down, 458 up',flush=True)
    assert '20519 protein coding genes identified 344 loci where H3K27me1 was downregulated (1.7%) and 458 where it was upregulated (2.2%)' in paper
    analyses={k:labels(f) for k,f in PATH.items()}
    counts=[]
    fits=[]
    for label,x in analyses.items():
        for subset,use in [('all',np.ones(len(x),bool)),('exclude_mito',x.chrom.ne('chrM')),('auto',x.chrom.isin(AUTO))]:
            ids=x.index[use]
            v=x.loc[ids]
            counts.append(dict(version=label,subset=subset,n=len(v),up=v.up.sum(),down=v.down.sum(),
                               positive=v.Fold.gt(0).sum(),negative=v.Fold.lt(0).sum(),median=v.Fold.median()))
    counts=pd.DataFrame(counts)
    print(counts.to_string(index=False),flush=True)
    write(counts,TAB/'h3k27me1_versions.tsv')
    candidates={}
    for name,path in SOURCES.items():
        a=source(path)
        for gap in [-1,0,1]:
            d=components(a,gap)
            allset=d[d.chrom.isin(MAJOR)]
            for label,x in analyses.items():
                m=x.merge(d,on=COLUMNS,how='left',validate='1:1')
                n=m.span.notna().sum()
                fits.append(dict(version=label,bed=name,max_gap=gap,raw_tx=len(a),components=len(d),major=len(allset),
                                 rows=len(m),exact=n,missing=len(x)-n,extra=len(d)-n))
                if label=='v2':candidates[name,gap]=m
    z=pd.DataFrame(fits)
    print(z.sort_values(['missing','extra']).head(14).to_string(index=False),flush=True)
    write(z,TAB/'h3k27me1_candidates.tsv')
    return candidates,analyses,z

if __name__=='__main__':compare()
