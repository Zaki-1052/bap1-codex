# investigations/long_genes/regions_long.py
"""Collect the same gene spans for RNA, modification, histones, accessibility and contact assays."""
import argparse
import json
import bioframe as bf
import pyBigWig
import pyarrow as pa
from scipy.sparse import csr_matrix
from measure import *
from regions import clean

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
RNA=HERE.parent/'rna/tables'
PERT=HERE.parent/'perturbation_rna/results'
NUC=HERE.parent/'nuclear/results'
CACHE=W/'retained/nuclear'
NETWORK=CACHE/'network'
EXT=W/'downloads/nuclear'
HIC_REP=[g+'_M'+str(i) for g in ['ctrl','mut'] for i in range(1,4)]
LABS=[a+'_'+s for a in ['P13','adult'] for s in HIC_REP]
HEALTHY=['d8_ctrl_m6','d14_ctrl_NovaXP_setA']
TAG=['brd4_loss','etv1_loss','etv1_gain']
REDUCED=read(R/'manifests/chromatin_tracks.tsv').query("role=='primary'").copy()
pa.set_cpu_count(1)
pa.set_io_thread_count(1)


def generate():
    t=read(RNA/'gencode_vM10_genes_bed_coordinates.tsv')
    assert t.gene_id_unversioned.is_unique
    t=t.rename(columns={'gene_id_unversioned':'gid','gene_symbol':'name'})
    t['length']=t.end-t.start
    z=read(PERT/'published_gene_sets.tsv').query("panel_type=='contact_long_gene'")
    assert set(z.panel)==set(TAG)
    assert z.gid.isin(t.gid).all()
    t=t.loc[t.chrom.isin(AUTO)&(t.length.ge(100000)|t.gid.isin(z.gid))].reset_index(drop=True)
    t=clean(t)
    for tag in TAG:t[tag]=t.gid.isin(z[z.panel==tag].gid)
    a,b,c=[t[q] for q in TAG]
    assert not (b&c).any()
    t["panel"]=np.select([a&b,a&c,a,b,c],["both_down","opposite","Brd","Etv","Etv_up"],default="other")
    t['center']=(t.start+t.end)//2
    t['tss']=np.where(t.strand=='+',t.start,t.end-1)
    t['mb5']=t.chrom+'_'+(t.center//5000000).astype(str)
    for tag in ['enh','gene','lab','hgd']:
        r=read(NUC/f'{tag}_loci.tsv.gz')
        t[tag+'_touch']=overlap_mask(t,r)
    # Sepp normal granule-cell expression is independent of the Bap1 cohorts.
    annotation=read(PERT/'sepp_gene_reference.tsv.gz')
    names=['P7_diff2_vs_GCP','P14_defined_vs_diff2','adult_vs_P14_defined']
    cols=['gid']+[s+'_logFC' for s in names]+[a+'_GC_defined_'+x for a in ['adult','P14','P7'] for x in ['specificity','mean_gc_cpm']]
    t=t.merge(annotation[cols],on='gid',validate='one_to_one',how='left')
    effects=read(PERT/'bap1_effects.tsv.gz')
    for age in ['adult','p12']:
        v=effects.loc[effects.stage==age,['gid','chrom','start','end','baseline','bap1','se','q']].copy()
        v=v.rename(columns={k:age+'_first_'+k for k in ['baseline','bap1','se','q']})
        t=t.merge(v,on=['gid',*COLUMNS],validate='one_to_one',how='left',indicator=True)
        assert t._merge.eq('both').all()
        t=t.drop(columns=['_merge'])
        d=read(RNA/f'salmon_{age}_adjusted_genes.tsv').set_index('gene_id').loc[t.gene_id].reset_index()
        assert np.array_equal(d[COLUMNS].to_numpy(),t[COLUMNS].to_numpy())
        for key,label in zip(['baseMean','log2FoldChange','lfcSE','padj'],['mean','RNA','se','q']):
            t[age+'_'+label]=d[key].values
    v=read(RNA/'salmon_joint_adjusted_genotype_age_interaction.tsv').set_index('gene_id').loc[t.gene_id]
    t['interaction_RNA']=v.log2FoldChange.values
    t['interaction_se']=v.lfcSE.values
    t['interaction_q']=v.padj.values
    print(pd.crosstab(t.panel,t.biotype).to_string(),flush=True)
    print('missing RNA markers',t.groupby('panel').agg(n=('gid','size'),young=('p12_RNA','count'),adult=('adult_RNA','count'),
          sepp=('adult_GC_defined_mean_gc_cpm','count'),cre=('cre','sum'),artifact=('artifact','sum')).to_string(),flush=True)
    print('non-autosomal or below length')
    print(z[~z.gid.isin(t.gid)][['panel','gid','all_symbols']])
    print(t.loc[t.length.lt(100000),['panel','name','gid','length']])
    write(t,TAB/'genes.tsv.gz')
    return t


def coords():
    return read(TAB/'genes.tsv.gz')


def weights(x,bins):
    """Lengths in bp for every interval's overlap with each retained bin."""
    assert x.index.equals(pd.RangeIndex(len(x))) and bins.index.equals(pd.RangeIndex(len(bins)))
    pairs=bf.overlap(x[COLUMNS],bins[COLUMNS],how='inner',return_overlap=True,return_index=True)
    shared=(pairs.overlap_end-pairs.overlap_start).to_numpy(float)
    assert (shared>0).all()
    w=csr_matrix((shared,(pairs['index'].to_numpy(int),pairs['index_'].to_numpy(int))),shape=(len(x),len(bins)))
    width=w.sum(axis=1).A1
    assert (width<=x.end.to_numpy()-x.start.to_numpy()).all()
    return w,width


def ratio(x,y):
    return np.divide(x,y,where=y>0,out=np.full(np.broadcast_shapes(x.shape,y.shape),np.nan))


def lab_signals(t):
    """Use only complete 1 kb tiles interior to each gene and outside both blacklists."""
    n=len(t)
    trimmed=t[COLUMNS].copy()
    trimmed['start']=((trimmed.start+999)//1000)*1000
    trimmed['end']=(trimmed.end//1000)*1000
    assert (trimmed.end>trimmed.start).all()
    tr=REDUCED.track.tolist()
    assert set(tr)<=set(track_order())
    dna=ecolumns()
    nref=np.zeros(n)
    ncg=nref.copy()
    valid=nref.copy()
    signal=np.full((n,len(tr)),np.nan)
    rates=np.full((n,len(dna)),np.nan)
    log=[]
    for c,ids in t.groupby('chrom').indices.items():
        src=BASE/'tiles'/(c+'.parquet')
        d=pd.read_parquet(src,columns=COLUMNS+['ncg','nref']+dna+tr,use_threads=False)
        assert d.chrom.eq(c).all() and np.array_equal(d.start.values,np.arange(0,LENGTHS[c],1000))
        ok=clean(d[COLUMNS]).clean&((d.end-d.start)==1000)
        d=d.loc[ok].reset_index(drop=True)
        x=trimmed.iloc[ids].reset_index(drop=True)
        w,width=weights(x,d)
        assert np.all(w.data==1000)
        valid[ids]=width
        w.data/=1000.
        nref[ids]=w@d.nref.values
        ncg[ids]=w@d.ncg.values
        p=d[dna].to_numpy(float)
        assert np.array_equal(np.isfinite(p).all(axis=1),d.ncg.gt(0))
        assert np.isnan(p[d.ncg.eq(0)]).all()
        rates[ids]=ratio(w@(np.nan_to_num(p)*d.ncg.to_numpy()[:,None]),ncg[ids,None])
        signal[ids]=ratio(w@d[tr].to_numpy(float),(width/1000)[:,None])
        # Validate a well-covered body with direct measurements of unrounded genomic windows.
        for j in np.flatnonzero((width==(x.end-x.start).to_numpy())&(ncg[ids]>=100))[:1]:
            i=ids[j]
            start=x.start.to_numpy()[[j]]
            end=x.end.to_numpy()[[j]]
            n0,n1,direct=gc_and_calls(c,start,end)
            assert n0.item()==nref[i] and n1.item()==ncg[i]
            err=np.abs(direct.ravel()-rates[i]).max()
            assert err<2e-7
            k=tr.index('adult_ub_ctrl_all_1')
            diff=abs(binned_average(get_signal(c,tr[k]),start,end).item()-signal[i,k])
            assert diff<1.e-5
            log.append(dict(gid=t.gid.iat[i],chrom=c,n=ncg[i],CG_error=err,track=tr[k],error=diff))
        print(c,len(ids),width.sum(),flush=True)
    assert np.isfinite(signal[valid>0]).all()
    out=pd.concat([t[['gid']],pd.DataFrame(dict(nref=nref,ncg=ncg,valid_bp=valid,
               frac=valid/t.length.values)),pd.DataFrame(rates,columns=dna),pd.DataFrame(signal,columns=tr)],axis=1)
    write(out,TAB/'intervals.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(log),TAB/'tile_checks.tsv')
    print('intervals',out.shape,'checks',len(log),'supported',np.sum((out.frac>.5)&(out.ncg>=100)),flush=True)


def pc1(t):
    out=t[['gid']].copy()
    for age in ['P13','adult']:
        q=read(OUT/(age+'_pc1.tsv.gz'))
        keep=q.clean&q[HIC_REP].notna().all(axis=1)
        d=q.loc[keep].reset_index(drop=True)
        w,width=weights(t,d)
        mean=ratio(w@d[HIC_REP].to_numpy(),width[:,None])
        for j,s in enumerate(HIC_REP):out[age+'_'+s]=mean[:,j]
        out[age+'_frac']=width/t.length
    write(out,TAB/'pc1.tsv.gz',float_format='%.10g')
    print(out.filter(like='frac').describe(),flush=True)


def external_signal(t):
    """Exact per-gene means over the entire span in the independent study's six tracks."""
    files=read(NUC/'external_marks.tsv')
    key=['d4','d8','d14','etv','brd','wt_brd']
    labels=['H3K27ac_IVEd4_ctrl','H3K27ac_IVEd8_ctrl','H3K27ac_IVEd14_ctrl','H3K27ac_IVEd8_etv1-sg1-2',
          'H3K27ac_IVEd8_brd4-sg1-2','P22_Brd4_WT']
    z=t[['gid']].copy()
    for k,s in zip(key,labels):
        path=EXT/f'GSE339012_{s}.bigwig'
        assert hash_file(path)==files.loc[files.file.eq(path.name),'sha256'].item()
        with pyBigWig.open(str(path)) as bw:
            assert all(bw.chroms(c)==LENGTHS[c] for c in AUTO)
            z[k]=[bw.stats(r.chrom,int(r.start),int(r.end),type='mean',exact=True)[0] for r in t.itertuples()]
        assert z[k].notna().all() and z[k].min()>=0
        print(k,z[k].quantile([0,.25,.5,.75,1]).to_list(),flush=True)
    write(z,TAB/'external_signal.tsv.gz',float_format='%.10g')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('task',choices=['setup','lab','external'])
    a=p.parse_args()
    if a.task=='setup':
        t=generate()
        pc1(t)
    elif a.task=='lab':
        lab_signals(coords())
    elif a.task=='external':
        external_signal(coords())
