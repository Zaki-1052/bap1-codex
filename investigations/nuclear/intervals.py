# investigations/nuclear/intervals.py
"""Apply lab tracks and public perturbation signal to the same panels on mm10."""
from sources import *
from measure import get_signal,binned_average,ecolumns,gc_and_calls,tracks
from bin_tracks import grid
from regions import genes,distance_to_nearest,clean
import argparse,pyBigWig,h5py,pyarrow as pa

LAYER=CACHE/'intervals'
LAYER.mkdir(exist_ok=True)
SOURCES=['enh','gene','ac','etv_ac','hgd','lab']
EXTERNAL={'d4':'H3K27ac_IVEd4_ctrl','d8':'H3K27ac_IVEd8_ctrl','d14':'H3K27ac_IVEd14_ctrl',
          'etv':'H3K27ac_IVEd8_etv1-sg1-2','brd':'H3K27ac_IVEd8_brd4-sg1-2','wt_brd':'P22_Brd4_WT'}
MARKS=tracks().query("role=='primary'").reset_index(drop=True)
pa.set_io_thread_count(1);pa.set_cpu_count(1)
def setup():
    q=[]
    for label in SOURCES:
        x=read(TAB/f'{label}_loci.tsv.gz')
        assert x.autosomal.eq(x.chrom.isin(AUTO)).all()
        d=x.loc[x.autosomal].copy()
        d['panel']=label
        d['source_index']=d.index
        q.append(d[['chrom','start','end','center','panel','source_index','clean']])
    data=pd.concat(q,ignore_index=True)
    for key in ['lineage','frank']:
        p=W/'retained'/('lineage/loci' if key=='lineage' else 'development/frank')
        x=pd.read_parquet(p/'anchors.parquet')
        assert x.index.equals(pd.RangeIndex(len(x)))
        t=x[['chrom','center']].copy()
        t['panel']=key
        t['source_index']=t.index
        t['start']=t.center-500
        t['end']=t.center+501
        t['clean']=x.clean
        q.append(t[data.columns])
    allq=pd.concat(q,ignore_index=True)
    allq['width']=allq.end-allq.start
    assert ((allq.start>=0)&(allq.end<=allq.chrom.map(LENGTHS))&(allq.width>0)).all()
    assert not allq.duplicated(['panel','source_index']).any()
    print(allq.groupby('panel').size().to_string(),flush=True)
    allq.to_parquet(LAYER/'requests.parquet',index=False,compression='zstd')
    return allq

def lab():
    x=setup()
    x=x[x.panel.isin(SOURCES)].reset_index(drop=True)
    g=genes()
    x['tss_dist']=distance_to_nearest(x,g)
    x['tss_inside']=overlap_mask(x,g.assign(start=g.tss,end=g.tss+1))
    x['coding_body']=overlap_mask(x,g[g.gene_type=='protein_coding'])
    x['cgi']=overlap_mask(x,read(OUT/'islands.tsv.gz'))
    x['in_atac']=overlap_mask(x,read(OUT/'atac.tsv.gz'))
    x['in_ub']=overlap_mask(x,read(OUT/'ub.tsv.gz'))
    names=MARKS.track.to_list()
    mat=np.full((len(x),len(names)),np.nan)
    dna=np.full((len(x),32),np.nan)
    nref=np.zeros(len(x),int)
    ncg=nref.copy()
    for c,i in x.groupby('chrom').indices.items():
        a=x.start.to_numpy()[i];b=x.end.to_numpy()[i]
        nref[i],ncg[i],rates=gc_and_calls(c,a,b)
        dna[i]=rates.reshape(len(i),-1)
        for j,k in enumerate(names):mat[i,j]=binned_average(get_signal(c,k),a,b)
        print(c,len(i),flush=True)
    assert np.isfinite(mat).all() and mat.min()>-1.e-5
    assert np.isfinite(dna[ncg>0]).all() and np.isnan(dna[ncg==0]).all()
    d=pd.concat([x.assign(nref=nref,ncg=ncg),pd.DataFrame(dna,columns=ecolumns()),
                 pd.DataFrame(mat,columns=names)],axis=1)
    write(d,TAB/'site_values.tsv.gz',float_format='%.10g')
    print('lab complete',d.shape,flush=True)

def external():
    q=pd.read_parquet(LAYER/'requests.parquet')
    checks=[]
    initial=read(TAB/'external_marks.tsv')
    for key,label in EXTERNAL.items():
        src=PUB/f'GSE339012_{label}.bigwig'
        out=LAYER/(key+'.parquet')
        rec=LAYER/(key+'.tsv')
        if out.exists() and rec.exists():
            # A resume cannot silently reuse different inputs.
            old=read(rec)
            assert old.sha256.eq(hash_file(src)).all() and old.index_sha.eq(hash_file(LAYER/'requests.parquet')).all()
            assert old.result_sha.eq(hash_file(out)).all()
            checks.append(old)
            print('verified',key,len(old),flush=True)
            continue
        ident=hash_file(src)
        assert initial.loc[initial.file==src.name,'sha256'].item()==ident
        rows=[]
        y=np.full(len(q),np.nan)
        with pyBigWig.open(str(src)) as bw:
            for c,i in q.groupby('chrom').indices.items():
                signal,err,n=grid(bw,c)
                a=q.start.to_numpy()[i];b=q.end.to_numpy()[i]
                y[i]=binned_average(signal,a,b)
                rng=np.random.default_rng(int(c[3:])+151)
                for j in rng.choice(i,5):
                    exact=bw.stats(c,int(q.start.iat[j]),int(q.end.iat[j]),type='mean',exact=True)[0]
                    assert np.isclose(exact,y[j],rtol=1.e-5,atol=1.e-6),(j,exact,y[j])
                rows.append(dict(mark=key,chrom=c,intervals=n,n=len(i),error=err,mean=signal.mean(),sha256=ident))
                print(key,c,err,n,flush=True)
        assert np.isfinite(y).all() and y.min()>=-1.e-6
        pd.DataFrame({key:y}).to_parquet(out,index=False)
        log=pd.DataFrame(rows).assign(index_sha=hash_file(LAYER/'requests.parquet'),result_sha=hash_file(out))
        write(log,rec)
        checks.append(log)
    write(pd.concat(checks,ignore_index=True),TAB/'public_signal_checks.tsv')
    paired=pd.concat([q]+[pd.read_parquet(LAYER/(k+'.parquet')) for k in EXTERNAL],axis=1)
    assert paired.columns.is_unique and len(paired)==len(q)
    paired.to_parquet(LAYER/'combined.parquet',index=False,compression='zstd')
    write(paired[paired.panel.isin(SOURCES)],TAB/'zhao_signal.tsv.gz',float_format='%.10g')
    print('external complete',paired.shape,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('step',choices=['lab','external','all'])
    args=p.parse_args()
    if args.step in ['lab','all']:lab()
    if args.step in ['external','all']:external()
