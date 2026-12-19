# investigations/polycomb/code/anchors.py
"""Prepare fixed anchor populations and individual-library measurements from validated common panels."""
import pysam
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
from helpers import *
from measure import pc_at,cgrates,ecolumns,coordinates
from regions import center_window

HOLDOUT=['chr3','chr7','chr11','chr15','chr19']
ALL_ASSAYS=['ub','ac','atac','genes']
GAPS=L/'workdir/Func_annotation_v2/mm10_gaps.bed'
MARKS={'adult':['me3','ac','ub','atac','ring','k36me2','k36me3','zac','zub','z','k4','k27me1','gst'],
       'P12':['me3','ac','ub','k4'],'early':['zac','zub','z']}
PUBLIC=['ac_P7','ac_P60','dhs_P7','dhs_P14','dhs_P60','zic_P7','zic_P60','me3_P7','me3_P14','me3_P60',
        'me3_wt','me3_kdm6b','me3_div1','me3_div7']

def key(stage,mark):
    return mark if stage=='adult' else 'e_'+mark

def summarize(x):
    """Per-peak signal means, log means and individual genotype shifts. The 1 is in native track units."""
    out={}
    for stage,marks in MARKS.items():
        for mark in marks:
            base=key(stage,mark)
            ctrl=x[tracknames(mark,'ctrl',stage)].to_numpy(dtype=float)
            assert ctrl.shape[1]>0
            out[base+'_c']=np.log2(1+ctrl).mean(axis=1)
            out[base+'_lc']=ctrl.mean(axis=1)
            if stage=='P12' and mark=='k4':continue
            mut=x[tracknames(mark,'mut',stage)].to_numpy(dtype=float)
            assert mut.shape==ctrl.shape
            out[base+'_m']=np.log2(1+mut).mean(axis=1)
            out[base+'_lm']=mut.mean(axis=1)
            out[base+'_d']=out[base+'_m']-out[base+'_c']
            out[base+'_ld']=out[base+'_lm']-out[base+'_lc']
            out[base+'_av']=(out[base+'_m']+out[base+'_c'])/2
            if mark=='me3':
                for prefix,ids in (('a',[0,1]),('b',[2,3])):
                    out[base+'_'+prefix+'_c']=np.log2(1+ctrl[:,ids]).mean(axis=1)
                    out[base+'_'+prefix+'_m']=np.log2(1+mut[:,ids]).mean(axis=1)
                    out[base+'_'+prefix+'_d']=out[base+'_'+prefix+'_m']-out[base+'_'+prefix+'_c']
    return pd.DataFrame(out).astype('f4')

def cgsummary(x):
    y=cgrates(x)
    z={}
    q=qc_samples()
    for stage in ('adult','P12'):
        for suffix,gt in (('c','control'),('m','mutant')):
            idx=(q.stage==stage)&(q.condition==gt)
            assert sum(idx)==4
            m,h=y[:,idx].mean(axis=1).T
            for f,v in [('mc',m),('hmc',h),('sum',m+h),('share',np.divide(h,m+h,out=np.full_like(h,np.nan),where=(m+h>0)))]:
                z[key(stage,f)+'_'+suffix]=v
        for f in ['mc','hmc','sum','share']:
            base=key(stage,f)
            z[base+'_d']=z[base+'_m']-z[base+'_c']
            z[base+'_av']=(z[base+'_m']+z[base+'_c'])/2
    return pd.DataFrame(z).astype('f4')

def ref_info(x):
    props=np.empty((len(x),3),dtype='f4')
    with pysam.FastaFile(str(FA)) as f:
        for chrom,i in x.groupby("chrom").indices.items():
            ref=f.fetch(chrom)
            for j,a,b in zip(i,x.start.to_numpy()[i],x.end.to_numpy()[i]):
                seq=ref[a:b]
                gc=seq.count('C')+seq.count('G')
                cpg=ref[a:b+1].count('CG')
                props[j]=(gc/(b-a),cpg,seq.count('N')/(b-a))
    assert (props[:,1]==x.nref).all()
    return pd.DataFrame(props,columns=['gc','cpg','nfrac'])

def annotate(assay):
    # Sites remain identified by their original measurement row even after masking.
    q=fetch(assay,"near" if assay!="genes" else "tss")
    body=coordinates(assay).set_index("row").loc[q.row].reset_index()
    if assay=="genes":body["center"]=body.tss
    body["assay"]=assay
    body["held"]=body.chrom.isin(HOLDOUT)
    body["landmark"]=(assay+"_"+body.row.astype(str))
    u=center_window(body,4001)
    body["clear4k"]=clean(u).clean & ~overlap_mask(u,bed(GAPS))
    body["eligible"]=body.clean & body.clear4k
    for name in ('normal_ac','normal_me3','P60_ac','P60_me3','epi_ac','epi_me3','epi_ac_mut','epi_me3_mut','P12_ac','P12_me3'):
        body[name]=overlap_mask(point(body),bed(PATHS[name]))
    for nm in ('ub','ac','me3','atac'):
        p=read(OUT/f'{nm}.tsv.gz')
        for direction in ('gain','loss'):
            body[nm+'_'+direction]=overlap_mask(point(body),p[p.clean&p.direction.eq(direction)])
    # Local coverage of individual historical acetylated intervals by peak summits.
    y=read(TAB/'original_me3_ac.tsv.gz')
    y=y[y.clean].copy().reset_index(drop=True)
    i,j=find_overlaps(point(body),y).T
    assert len(np.unique(i))==len(i)
    for k in ('Fold','FDR','width'):
        val=np.full(len(body),np.nan)
        val[i]=y[k].to_numpy()[j]
        body['historic_'+k]=val
    # Neighborhood-level outputs. Keep clean coordinates separate from eligibility.
    for age in ['adult','P13']:
        z=pc_at(body,age)
        for field,col in [('c','wt'),('m','mutant'),('d','delta')]:
            body[('pc_' if age=='adult' else 'e_pc_')+field]=z[col].where(z.clean.eq(True))
    rna=pd.read_parquet(W/"retained/contacts/rna25.parquet",columns=['chrom','start','cov_count','cov_mean','cov_change','cov_logfold','near_100_mean','near_100_change','near_500_mean','near_500_change'])
    assert not rna.duplicated(['chrom','start']).any()
    key25=pd.MultiIndex.from_arrays([body.chrom,(body.center//25000)*25000])
    y=rna.set_index(['chrom','start']).reindex(key25).reset_index(drop=True)
    body=pd.concat([body,y.add_prefix('rna_')],axis=1)
    # These peaks use the verified coordinate mapping. A missing annotation is not a zero.
    ext=pd.read_parquet(W/'retained/development/public_calls.parquet')
    ext=ext[ext.assay==assay].copy().set_index('row').reindex(body.row).reset_index(drop=True)
    assert ((ext.chrom==body.chrom)&(ext.center==body.center)|ext.chrom.isna()).all()
    for n in PUBLIC:
        ks=[f for f in ext.columns if f.startswith(n+'_r') and not f.endswith('_near')]
        assert len(ks) in [2,3]
        body['ext_'+n]=(ext[ks]>0).sum(axis=1).where(ext.chrom.notna()).astype('float32')
    assert body.landmark.is_unique
    print(assay,len(body),"mapped",ext.chrom.notna().sum(),"eligible",body.eligible.sum(),flush=True)
    body.to_parquet(RET/f'{assay}_anchor.parquet',compression='zstd',index=False)
    for w in (["body","tss"] if assay=="genes" else ["body","core","near","local"]):
        a=fetch(assay,w).set_index('row').loc[body.row].reset_index()
        assert a.chrom.equals(body.chrom)
        vel=pd.concat([a[['row','start','end','nref','ncg']],summarize(a),cgsummary(a)],axis=1)
        if w in ('near','tss'):vel=pd.concat([vel,ref_info(a)],axis=1)
        assert vel.columns.is_unique
        vel.to_parquet(RET/f'{assay}_{w}.parquet',compression='zstd',index=False)

def read_panel(assay='ub',window='local',use='training',filter_eligible=True):
    a=pd.read_parquet(RET/f'{assay}_anchor.parquet',use_threads=False)
    d=pd.read_parquet(RET/f'{assay}_{window}.parquet',use_threads=False)
    assert a.row.equals(d.row)
    v=pd.concat([a,d.drop(columns=['row','start','end'])],axis=1)
    assert v.columns.is_unique
    if filter_eligible:v=v[v.eligible]
    if use=="training":v=v[~v.held]
    elif use=="holdout":v=v[v.held]
    elif use!="all":raise ValueError(use)
    return v.reset_index(drop=True)
if __name__=='__main__':
    for assay in ALL_ASSAYS:
        annotate(assay)
    write(pd.DataFrame([dict(path=f,sha256=hash_file(f),size=f.stat().st_size) for f in [GAPS,W/'retained/contacts/rna25.parquet',W/'retained/development/public_calls.parquet']]),TAB/'additional_inputs.tsv')
