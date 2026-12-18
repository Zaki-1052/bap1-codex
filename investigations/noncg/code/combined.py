# investigations/noncg/code/combined.py
"""A compact site-matched cross-check using the two transferred group-average EM tracks."""
from pathlib import Path
import sys,os,subprocess,argparse
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import pysam,pyBigWig
from pilot_extract import OUT,ROOT,REF,encode,direct,CODE,AUT,sha256
from pair_sites import LOC,TAGS
from atac_integration import BASE as SPATIAL
from dna_matched import DNA
from pilot_quantify import load
from panel_features import get_frame

BASE=Path(os.environ['RAW'])/'combined'
BWS={k:ROOT/'new/noncg-combined'/f'nonCG_{k}.bw' for k in ['ctrl','mut']}
CORE=['CAC','CAother','CC','CTC','otherCT']
MAP=np.array([0,1,1,1,2,3,4,5],dtype=np.uint8)
OUTV=['n','ctrl','mut']
CHUNK=4_000_000
FULL=AUT+['chrX','chrY','chrM']

def positions():
    t=load()
    t=t[t.feature.isin(['gene','GST401','GSTbroad'])]
    dfs=[t[['chr','start','end','row','feature']]]
    a=pd.read_parquet(SPATIAL/'intervals.parquet').query('assay=="atac"')
    for key,lo,hi in [('core',-200,201),('left',-2000,-500),('right',501,2001)]:
        dfs.append(pd.DataFrame(dict(chr=a.chrom,start=a.center+lo,end=a.center+hi,row=a.id,feature=key)))
    p=pd.read_parquet(OUT/'motif_matched_pairs.parquet')
    p=p[(p.subset=='main')&(p.emseq_CAother!=0)]
    for tag in ['CAC','CTC']:
        dfs.append(pd.DataFrame(dict(chr=p.chr,start=p[tag+'_start'],end=p[tag+'_start']+200,row=p.row,feature='pair_'+tag)))
    intervals=pd.concat(dfs,ignore_index=True)
    assert not intervals.duplicated(['chr','feature','row']).any()
    return intervals

def run(chrom):
    p=pd.read_parquet(BASE/'queries.parquet',filters=[('chr','=',chrom)])
    with pysam.FastaFile(str(REF)) as fa:
        text='NN'+fa.fetch(chrom).upper()+'NN'
    length=len(text)-4
    s=CODE[np.frombuffer(text.encode('ascii'),np.uint8)]
    bws=[pyBigWig.open(str(path)) for path in BWS.values()]
    assert all(bw.chroms(chrom)==length for bw in bws)
    cuts=np.unique(np.r_[p.start,p.end,0,length]).astype('i4')
    assert cuts[0]==0 and cuts[-1]==length
    bins=np.zeros((len(cuts),6,3),dtype=np.float64)
    meta=dict(chr=chrom,n_ctrl=0,n_mut=0,n_common=0,n_nonCH=0,n_checked=0)
    for lo in range(0,length,CHUNK):
        hi=min(lo+CHUNK,length)
        vals=[bw.values(chrom,lo,hi,numpy=True) for bw in bws]
        assert all(len(x)==hi-lo for x in vals)
        ci,mi=[np.isfinite(x) for x in vals]
        meta['n_ctrl']+=int(ci.sum());meta['n_mut']+=int(mi.sum())
        idx=np.flatnonzero(ci&mi).astype(np.int32)
        if not len(idx):continue
        data=[v[idx] for v in vals]
        assert all((v.min()>=0 and v.max()<=1) for v in data)
        pp=idx+lo
        code=encode(s,pp)
        meta['n_common']+=len(code)
        meta['n_nonCH']+=int((code==16).sum())
        for i in [0,len(idx)//2,len(idx)-1]:
            assert direct(text,pp[i])==code[i]
            for j,bw in enumerate(bws):
                a=int(pp[i])
                q=bw.intervals(chrom,a,a+1)
                assert len(q)==1 and q[0][0]<=a<q[0][1] and q[0][2]==data[j][i]
                meta['n_checked']+=1
        # Split at only the pre-existing feature endpoints. No reads or chromosomes are written.
        left=max(0,cuts.searchsorted(lo,'right')-1)
        right=cuts.searchsorted(hi,'left')
        edge=cuts[left:right+1]
        shift=pp.searchsorted(edge)
        assert shift[0]==0 and shift[-1]==len(pp)
        ib=np.repeat(np.arange(right-left,dtype='i4'),np.diff(shift))
        ib=6*ib+MAP[LOC[code]]
        for j,w in enumerate([None]+data):
            bins[left+1:right+1,:,j]+=np.bincount(ib,weights=w,minlength=(right-left)*6).reshape(-1,6)
    for bw in bws: bw.close()
    if chrom in AUT:assert meta['n_nonCH']<meta['n_common']*.001
    cs=bins.cumsum(axis=0)
    tab=cs[cuts.searchsorted(p.end)]-cs[cuts.searchsorted(p.start)]
    for i,ctx in enumerate(CORE):
        for j,stat in enumerate(OUTV):
            p[ctx+'_'+stat]=tab[:,i,j]
    p.to_parquet(BASE/f'{chrom}.parquet',index=False,compression='zstd')
    pd.DataFrame([meta]).to_csv(BASE/f'{chrom}_qc.tsv',sep='\t',index=False)
    print(meta,flush=True)

def combine():
    p=pd.concat([pd.read_parquet(BASE/f'{chrom}.parquet') for chrom in AUT],ignore_index=True)
    qc=pd.concat([pd.read_csv(BASE/f'{chrom}_qc.tsv',sep='\t') for chrom in FULL],ignore_index=True)
    sources=[]
    for k,path in BWS.items():
        with pyBigWig.open(str(path)) as b:
            assert int(qc['n_'+k].sum())==b.header()['nBasesCovered'],(k,qc['n_'+k].sum(),b.header())
            sources.append(dict(path=str(path),size=path.stat().st_size,mtime_ns=path.stat().st_mtime_ns,n_covered=b.header()['nBasesCovered']))
    pd.DataFrame(sources).to_csv(OUT/'combined_inputs.tsv',sep='\t',index=False)
    qc.to_csv(OUT/'combined_qc.tsv',sep='\t',index=False)
    for stat in OUTV:
        p['CA_'+stat]=p['CAC_'+stat]+p['CAother_'+stat]
        p['CH_'+stat]=p['CA_'+stat]+p['CC_'+stat]+p['CTC_'+stat]+p['otherCT_'+stat]
    for tag in CORE+['CA','CH']:
        assert (p[tag+'_n']>=0).all()
        for group in ['ctrl','mut']:
            assert (p[tag+'_'+group]<=p[tag+'_n']+1e-6).all()
    d=load()
    g=p[p.feature=='gene'].merge(d[['row','gene_id']],on='row',validate='one_to_one')
    deep=pd.read_csv(OUT/'deep_gene.tsv.gz',sep='\t')
    z=g.merge(deep[deep.analysis][['gene_id','CH_ctrl','CH_mut','CH_d_raw','CA_ctrl','CA_mut','CA_d_raw']],on='gene_id',validate='one_to_one',suffixes=('','_deep'))
    assert len(z)==19600
    check=[]
    for ctx in ['CA','CH']:
        for key in ['ctrl','mut','delta']:
            v=100*(z[ctx+'_mut']-z[ctx+'_ctrl'])/z[ctx+'_n'] if key=='delta' else 100*z[ctx+'_'+key]/z[ctx+'_n']
            w=z[ctx+'_d_raw'] if key=='delta' else z[ctx+'_'+key+'_deep']
            check.append(dict(context=ctx,field=key,n=len(z),pearson=v.corr(w),rho=v.corr(w,method='spearman'),median_abs_error_pp=(v-w).abs().median(),mean_pooled=v.mean(),mean_deep=w.mean()))
    chk=pd.DataFrame(check)
    print(chk.to_string(index=False))
    chk.to_csv(OUT/'combined_identity.tsv',sep='\t',index=False)
    if (chk.pearson<.9).any(): raise ValueError('Check identity or weighting of pooled tracks.')
    p.to_parquet(OUT/'combined_intervals.parquet',index=False,compression='zstd')
    tests=[]
    def evaluate(x,info):
        for ctx in ['CAC','CA','CC','CAother','CTC']:
            y=x.loc[x[ctx+'_n']>0]
            if len(y)==0:continue
            n=y[ctx+'_n']
            a=y[ctx+'_ctrl'];b=y[ctx+'_mut']
            v=100*(b-a)/n
            tests.append(dict(**info,context=ctx,n_interval=len(x),n_observed=len(y),n_sites=n.sum(),n_increase=(v>1e-6).sum(),n_decrease=(v< -1e-6).sum(),
                              ctrl=100*a.sum()/n.sum(),mut=100*b.sum()/n.sum(),delta_site=100*(b.sum()-a.sum())/n.sum(),
                              delta_locus=v.mean(),median=v.median()))
    for mark in ['GST401','GSTbroad']:
        t=get_frame(mark,['row','core_cre','signal_ok','nref','nref_200','cg_mc_log2fc','group'])
        h=p.loc[p.feature==mark].merge(t,on='row',validate='one_to_one')
        for group,x in h.loc[~h.core_cre].groupby('group'):
            evaluate(x,dict(assay=mark,group=group,subset='noncre'))
            if mark=='GST401':
                evaluate(x[x.signal_ok&(x.nref_200==0)&(x.end-x.start==401)],dict(assay=mark,group=group,subset='CpGabsent'))
                evaluate(x[x.signal_ok&(x.cg_mc_log2fc<=0)],dict(assay=mark,group=group,subset='sec56_CGnotincr'))
    a=pd.read_parquet(SPATIAL/'intervals.parquet').query('assay=="atac"')
    for label,regions in [('core',['core']),('flank',['left','right'])]:
        x=p[p.feature.isin(regions)].groupby('row').sum(numeric_only=True).merge(a[['id','direction','isolated']],left_index=True,right_on='id',validate='one_to_one')
        for k,y in x.groupby('direction'):
            evaluate(y,dict(assay='ATAC',group=k,subset=label))
            evaluate(y[y.isolated],dict(assay='ATAC_isolated',group=k,subset=label))
    m=pd.read_parquet(OUT/'motif_matched_pairs.parquet').query("subset=='main' and emseq_CAother!=0")
    for mark in ['pair_CAC','pair_CTC']:
        t=p.loc[p.feature==mark].merge(m[['chr','row','emseq_CAother']],on=['chr','row'],validate='one_to_one')
        for val,x in t.groupby('emseq_CAother'):
            evaluate(x,dict(assay=mark,group='high' if val>0 else 'low',subset='main'))
    tab=pd.DataFrame(tests)
    tab.to_csv(OUT/'combined_contrasts.tsv',sep='\t',index=False,float_format='%.9g')
    print(tab[tab.context=='CAC'].round(3).to_string(index=False))

def call(chrom):
    subprocess.run([sys.executable,__file__,'--child',chrom],check=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--child',choices=FULL)
    parser.add_argument('--combine-only',action='store_true')
    args=parser.parse_args()
    BASE.mkdir(exist_ok=True)
    if args.child:
        run(args.child)
    else:
        if not args.combine_only:
            for p in BWS.values():assert p.is_file()
            positions().to_parquet(BASE/'queries.parquet',index=False)
            with ThreadPoolExecutor(args.workers) as pool:list(pool.map(call,FULL))
        combine()
