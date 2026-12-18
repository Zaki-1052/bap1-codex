# investigations/contacts/code/multi25.py
"""Join common-site CG and individual chromatin measurements on 25-kb Hi-C bins."""
from common import *
import h5py, pyarrow as pa
import statsmodels.api as sm
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
CORE=Path(os.environ['WORK'])/'retained'
RR=ROOT.parents[1]
CMAN=RR/'manifests/chromatin_tracks.tsv'
EMAN=RR/'manifests/evoc_samples.tsv'
CG_M=['mc','hmc','total','fraction']
def metadata():
    tracks=pd.read_csv(CMAN,sep='\t',dtype={'batch':str})
    tracks=tracks.loc[tracks.role=='primary',['track','stage','mark','condition','batch','replicate']].copy()
    samples=pd.read_csv(EMAN,sep='\t',dtype={'batch':str})[['sample_id','stage','condition','batch','sex']]
    samples['condition']=samples.condition.map({'control':'ctrl','mutant':'mut'})
    assert samples['condition'].notna().all()
    md=tracks.assign(sex='unknown')
    for mark in CG_M:
        q=samples.rename(columns={'sample_id':'track'}).copy()
        q['track']=q.track+'_'+mark
        q['mark']=mark
        md=pd.concat([md,q],ignore_index=True)
    assert md.track.is_unique
    return tracks,samples,md

def tile_table():
    tracks,samples,md=metadata()
    d=pd.read_parquet(CACHE/'pc1_bins.parquet',use_threads=False)
    m=tracks.track.to_list()
    cg=[f'{s}_{k}' for s in samples.sample_id for k in ['mc','hmc']]
    columns=['chrom','start','end','nref','ncg']+m+cg
    output=[]
    sources=[CMAN,EMAN,RR/'results/core/cpg_sources.tsv',RR/'results/core/individual_tracks.tsv',
             RR/'code/core/measure.py',RR/'code/core/measure_all.py']
    for chrom in AUTOS:
        x=d[d.chrom.eq(chrom)].copy()
        p=CORE/'regions/tiles'/f'{chrom}.parquet'
        sources.append(p)
        z=pd.read_parquet(p,columns=columns,use_threads=False)
        assert z.chrom.eq(chrom).all()
        np.testing.assert_equal(z.start.to_numpy(),np.arange(len(z))*1000)
        idx=x.start.to_numpy()[:,None]//1000+np.arange(25)[None,:]
        assert (z.end.to_numpy()[idx[:,-1]]==x.end).all()
        means=z[m].to_numpy(dtype=float)[idx].mean(axis=1)
        calls=z[cg].to_numpy(dtype=float)[idx]
        ncg=z.ncg.to_numpy()[idx]
        nref=z.nref.to_numpy()[idx]
        assert np.array_equal(np.isnan(calls).all(axis=2),ncg==0)
        assert np.isfinite(calls[ncg>0]).all()
        numerator=(np.nan_to_num(calls)*ncg[:,:,None]).sum(axis=1)
        mm=np.divide(numerator,ncg.sum(axis=1)[:,None],out=np.full_like(numerator,np.nan),
                     where=ncg.sum(axis=1)[:,None]>0)
        assert np.nanmin(mm)>=0. and np.nanmax(mm)<=1.
        y=pd.DataFrame(np.column_stack([means,mm]),columns=m+cg,index=x.index)
        y['ncg']=ncg.sum(axis=1)
        y['nref']=nref.sum(axis=1)
        for s in samples.sample_id:
            total=y[s+'_mc']+y[s+'_hmc']
            y[s+'_total']=total
            y[s+'_fraction']=y[s+'_hmc']/total
        print(chrom,'bins',len(x),'clean',x.clean.sum(),'common CG median',y.loc[x.clean,'ncg'].median())
        # Independently check multiple 25 kb means against high-resolution arrays.
        picks=np.random.default_rng(int(chrom[3:])+30213).choice(x.index[x.clean],3,replace=False)
        with np.load(CORE/'cg'/f'{chrom}.npz') as h:
            pos=h['pos']; data=h['rates']
            assert h['sample_id'].tolist()==samples.sample_id.tolist()
            for row in picks:
                i,j=np.searchsorted(pos,[x.loc[row,'start'],x.loc[row,'end']])
                q=data[i:j]; q=q[np.all(q>=0,axis=(1,2))]
                assert len(q)==y.loc[row,'ncg']
                if len(q):
                    np.testing.assert_allclose(q.mean(axis=0).ravel()/1000,y.loc[row,cg].to_numpy(dtype=float),atol=1.e-7)
        for name in ['P12_me3_ctrl_230815_1','adult_ub_mut_all_1','adult_ac_ctrl_all_1']:
            with h5py.File(CORE/'signal'/f'{name}.h5','r') as f:
                for row in picks:
                    i=x.loc[row,'start']//50
                    np.testing.assert_allclose(f[chrom][i:i+500].mean(dtype=float),y.loc[row,name],atol=1.e-6)
        output.append(pd.concat([x,y],axis=1))
    allbins=pd.concat(output).sort_index()
    assert allbins.index.equals(d.index)
    allbins.to_parquet(CACHE/'multi25.parquet',index=False)
    tsv(allbins.loc[allbins.clean&allbins.both&allbins.flip],'multi25_libraries.tsv.gz')
    file_index(sources,'multi25_files.tsv')

def library_model(frame,values):
    # Conditions are balanced in the recorded sex and batch strata. Adjust where available.
    x=pd.DataFrame({'mut':frame.condition.eq('mut').astype(float)},index=frame.index)
    for k in ['batch','sex']:
        if frame[k].nunique()>1:
            x=pd.concat([x,pd.get_dummies(frame[k],prefix=k,drop_first=True,dtype=float)],axis=1)
    x=sm.add_constant(x)
    assert np.linalg.matrix_rank(x)==x.shape[1] and len(x)>x.shape[1]
    f=sm.OLS(values,np.asarray(x)).fit()
    ci=f.conf_int()[1]
    return [f.params[1],f.bse[1],ci[0],ci[1],f.pvalues[1],f.df_resid]

def compare_groups(d,case,alt,label,md):
    assert not (case&alt).any()
    columns=['subset','stage','mark','unit','n_case','n_other','n_ctrl','n_mut','ctrl_case','mut_case','ctrl_other','mut_other',
            'ctrl_diff','mut_diff','contrast','se','lo','hi','p','df','min_leave1','max_leave1','separated']
    rows=[];sample_rows=[]
    for (age,mark),frame in md.groupby(['stage','mark']):
        frame=frame.reset_index(drop=True)
        cg=mark in CG_M
        if cg:
            ok=d.ncg.ge(10)&d[frame.track].notna().all(axis=1)
            scale=100.
            unit='percentage_points'
        else:
            ok=pd.Series(True,index=d.index)
            scale=1.
            unit='log2_ratio'
        a=d.loc[case&ok,frame.track].to_numpy()*scale
        b=d.loc[alt&ok,frame.track].to_numpy()*scale
        assert np.isfinite(a).all() and np.isfinite(b).all()
        x=a.mean(axis=0); y=b.mean(axis=0)
        assert (x>0).all() and (y>0).all()
        values=x-y if cg else np.log2(x/y)
        stats=library_model(frame,values)
        mut=frame.condition.eq('mut').to_numpy()
        c=~mut
        trials=[]
        for i in range(len(frame)):
            m=np.arange(len(frame))!=i
            trials.append(values[mut&m].mean()-values[c&m].mean())
        sep=(values[mut].min()>values[c].max()) or (values[mut].max()<values[c].min())
        rows.append([label,age,mark,unit,len(a),len(b),c.sum(),mut.sum(),x[c].mean(),x[mut].mean(),y[c].mean(),y[mut].mean(),
                     values[c].mean(),values[mut].mean(),*stats,min(trials),max(trials),sep])
        sample_rows.extend([[label,age,mark,unit,row.track,row.condition,row.batch,row.sex,x[i],y[i],values[i]]
                            for i,row in enumerate(frame.itertuples())])
    summary=pd.DataFrame(rows,columns=columns)
    summary['q_within_comparison']=multipletests(summary.p,method='fdr_bh')[1]
    matrices=pd.DataFrame(sample_rows,columns=['subset','stage','mark','unit','track','condition','batch','sex',
                                            'case_mean','other_mean','difference'])
    return summary,matrices

def contrasts():
    tracks,samples,md=metadata()
    d=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean').reset_index(drop=True)
    group=d.both&d.flip
    non=d.never&d.flip
    out=[];points=[]
    for zone,label,case in [(group,'higher',d.held),(group,'still_A',d.in_A),
                           (group&(d.me3_shared_bp>=500),'shared_mark',d.held),
                           (non,'unmarked',d.held),
                           (d.both&(d.P13_ctrl>0)&(d.adult_ctrl>0),'stable_A',d.held)]:
        a,s=compare_groups(d,case&zone,~case&zone,label,md)
        out.append(a);points.append(s)
    alltab=pd.concat(out)
    alltab['q_across_all']=multipletests(alltab.p,method='fdr_bh')[1]
    print(alltab[alltab.subset.eq('higher')].round(5).to_string(index=False))
    tsv(alltab,'multi25_contrasts.tsv')
    tsv(pd.concat(points),'multi25_samples.tsv')
    agg={}
    for (age,mark),frame in md.groupby(['stage','mark']):
        x=d[frame.track]
        c=frame[frame.condition.eq('ctrl')].track
        m=frame[frame.condition.eq('mut')].track
        if mark in CG_M:
            vals=x*100
            vals=vals.where(d.ncg>=10)
        else:
            # Within-library percentile removes scalar differences, including across batches.
            vals=x.rank(axis=0,pct=True)*100.
        agg[f'{age}_{mark}_baseline']=vals[c].mean(axis=1)
        agg[f'{age}_{mark}_response']=vals[m].mean(axis=1)-vals[c].mean(axis=1)
    table=pd.concat([d[['chrom','start','end','nref','ncg','P13_ctrl','adult_ctrl','P13_change','adult_change','did','both','flip','held','in_A']],
                     pd.DataFrame(agg)],axis=1)
    table.to_parquet(CACHE/'multi25_effects.parquet',index=False)
    rho=[]
    for mark,series in agg.items():
        for score in ['P13_change','adult_change','did']:
            ix=group&series.notna()
            rho.append([mark,score,ix.sum(),spearmanr(series[ix],d.loc[ix,score]).statistic])
    tsv(pd.DataFrame(rho,columns=['measurement','score','n','rho']),'multi25_correlations.tsv')
    tsv(table.loc[group],'multi25_effects.tsv.gz')

if __name__=='__main__':
    info()
    if len(sys.argv)==1: tile_table()
    else: assert sys.argv[1:]==['contrasts']
    contrasts()
