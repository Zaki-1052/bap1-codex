# reviews/synthesis_recount/code/screen.py
"""Independent peak and date-screen reconstruction from the original controls and fragment counts."""
from paths import *
from itertools import product
import bioframe as bf
import bisect
import scipy.linalg

TEM=INV/'temporal_order/results'
MK=['ub','ac']
PRIMARY=['core','mid','outer']
GROUPS=['neither','U','A','both']
KEY=['chrom','start','end']
MASK=P/'mariner_hi-c'
LAB=Path(os.environ.get('LAB_2','/data2/rs_256'))/'workdir/Func_annotation_v2'
AC=LAB/'subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed'
AT=AC.parent/'ATAC_ctrl.bed'
NORMAL=INV.parent/'reviews/opus_audit/offset_marks/results/p99_own.tsv'

def bed(f):
    return pd.read_csv(f,sep='\t',header=None,comment='#',usecols=[0,1,2],names=KEY)
def exclusion(x,inputs):
    mask=pd.concat([bed(p) for p in inputs]+[pd.DataFrame([['chr8',30000000,72000000]],columns=KEY)],ignore_index=True)
    y=x[KEY].copy()
    y['start']=np.minimum(y.start,x.center-12500)
    y['end']=np.maximum(y.end,x.center+12500)
    return bf.count_overlaps(y,bf.merge(mask))['count'].to_numpy()==0

def centers():
    old=pd.read_parquet(D/'panel.parquet').query("panel=='element'").set_index('row').sort_index()
    peaks=bed(AC)
    peaks=peaks[peaks.chrom.isin(['chr'+str(i) for i in range(1,20)])].reset_index(drop=True)
    assert len(peaks)==19105 and np.array_equal(peaks[KEY],old[KEY])
    atac=bed(AT)
    atac['center']=atac.start+(atac.end-atac.start)//2
    points={c:sorted(g.center) for c,g in atac.groupby('chrom')}
    ctr=[]
    n=[]
    for t in peaks.itertuples():
        a=points[t.chrom]
        i=bisect.bisect_left(a,t.start)
        j=bisect.bisect_left(a,t.end)
        mid=t.start+(t.end-t.start)//2
        ctr.append(min(a[i:j],key=lambda z:abs(z-mid),default=mid))
        n.append(j-i)
    assert np.array_equal(ctr,old.center) and np.array_equal(n,old.n_atac)
    peaks['center']=ctr
    peaks['chrom_number']=peaks.chrom.str[3:].astype(int)
    inputs=[MASK/'abc/reference/mm10_merged_blacklist.bed',MASK/'tads/cre_artifact_blacklist.bed',LAB/'mm10_gaps.bed']
    assert all(f.exists() for f in inputs)
    excl=exclusion(peaks,inputs)
    assert np.array_equal(excl,old.clean)
    print('Peaks',len(peaks),'clean',excl.sum(),'ATAC midpoints',sum(np.array(n)>0))
    peaks['n_atac']=n
    peaks['active25']=bf.count_overlaps(peaks.assign(start=peaks.center-12500,end=peaks.center+12500)[KEY],peaks[KEY])['count'].to_numpy()
    assert np.array_equal(peaks.active25,old.active25)
    genes=read(INV.parent/'results/core/genes.tsv.gz').query("gene_type=='protein_coding'")
    starts=genes[['chrom','tss']].assign(start=genes.tss-2000,end=genes.tss+2001)
    def touches(ref):
        points=peaks.assign(start=peaks.center,end=peaks.center+1)
        return bf.count_overlaps(points[KEY],ref[KEY])['count'].to_numpy()>0
    for name,ref in [('prom',starts),('island',read(INV.parent/'results/core/islands.tsv.gz'))]:
        peaks[name]=touches(ref)
        assert np.array_equal(peaks[name],old[name])
    d={k:pd.read_parquet(D/f'dna_{k}.parquet').set_index('row').loc[peaks.index].astype('f8') for k in [*PRIMARY,'full','region']}
    complete=lambda req:np.column_stack([(t['n'+f]>0) for t in d.values() for f in req]).all(axis=1)
    expected=excl&(peaks.n_atac>0)&complete(['CG','CAC'])
    keep=expected&complete(['CC','other_CA','CTC'])
    support=pd.read_parquet(D/'support.parquet').set_index('row')
    assert np.array_equal(keep,support.loc[peaks.index,'main'])
    print('Stated CG and CAC',expected.sum(),'additional support',keep.sum())
    peaks['main']=keep
    peaks['no_overlap']=False
    # A deterministic maximal independent subset, defined without mark changes or DNA values.
    for chrom,g in peaks[keep].sort_values('center').groupby('chrom'):
        latest=-1
        for t in g.itertuples():
            if t.center-12500>=latest:
                peaks.loc[t.Index,'no_overlap']=True
                latest=t.center+12500
    print('Disjoint spans',peaks.no_overlap.sum())
    assert (peaks.query('no_overlap').sort_values('center').groupby('chrom').center.diff().dropna()>=25000).all()
    write(peaks,'support.tsv.gz')
    return peaks,d

def signal(peaks):
    original=read(TEM/'peak_counts.tsv.gz',index_col='id')
    expected=peaks.chrom+':'+peaks.start.astype(str)+'-'+peaks.end.astype(str)
    assert np.array_equal(expected,original.index)
    marks=read(D/'marks.tsv').set_index('name').query('main')
    marks['density']=read(D/'marks_qc.tsv').set_index('name').readable
    samples=read(TEM/'libraries.tsv').set_index('name')
    assert np.array_equal(marks.loc[samples.index,'density'],samples.readable_total)
    assert np.array_equal(marks.loc[samples.index,'gt'],samples.genotype)
    assert np.array_equal(marks.loc[samples.index,'collection'],samples.date)
    assert np.array_equal(marks.loc[samples.index,'stage'],samples.age)
    factors=read(NORMAL).query("set_id in ('adult_ac','adult_ub') and layer=='plotted'").set_index('track')
    # A sensitivity to library multipliers, rather than reconstructing the visualization itself.
    totals={}
    for nm,row in samples.query("age=='adult'").iterrows():
        track=f'adult_{row.mark}_{row.genotype}_all_{nm[-1]}'
        assert factors.loc[track,'condition']==row.genotype
        assert factors.loc[track,'batch']==row.date
        totals[nm]=factors.loc[track,'T_read']
    totals=pd.Series(totals)
    eligible=pd.Series(True,index=peaks.index)
    for k in MK:
        cols=samples.index[(samples['mark']==k)&samples.age.eq('adult')]
        eligible&=(original[cols].sum(1).to_numpy()>=60)
    y={}
    gen={}
    for z in [*PRIMARY,'full']:
        obs=pd.read_parquet(D/f'chromatin_{z}.parquet').set_index('row').loc[peaks.index].astype('f8')
        if z=='full':assert np.array_equal(obs[original.columns].to_numpy(),original.to_numpy())
        for (stage,mark,group),meta in marks.groupby(['stage','mark','gt']):
            v=obs[meta.index]
            if meta.kind.iloc[0]=='count':
                v=(v+.5)*1.e6/meta.density
            else:
                v=v+.05
            y[z,stage,mark,group]=np.log2(v.mean(1))
            if stage!='adult' or mark not in MK:continue
            for day,b in meta.groupby('collection'):
                part=v[b.index]
                y[z,mark,day,group]=np.log2(part.mean(1))
                if z=='full':
                    scaled=part*totals.loc[b.index]
                    gen['plot',mark,day,group]=np.log2(scaled.mean(1))
                    gen['geo',mark,day,group]=np.log2(part).mean(1)
                    gen['plot_geo',mark,day,group]=np.log2(scaled).mean(1)
                    gen['depth',mark,day,group]=np.log2(part.mean(1))
    return y,gen,eligible,samples

def build_groups(gen,eligible,selection,method,rule):
    m={}
    for k in MK:
        v=[gen[method,k,day,'mut']-gen[method,k,day,'ctrl'] for day in selection[k]]
        m[k]=pd.concat(v,axis=1).mean(1).loc[eligible]
    u=m['ub']
    a=m['ac']
    if rule=='group':
        big_u=u>=.5
        big_a=a<=-.5
        low_u=abs(u)<.15
        low_a=abs(a)<.15
    else:
        big_u=u>=u.quantile(.7)
        big_a=a<=a.quantile(.3)
        low_u=(u>u.quantile(.3))&(u<=u.quantile(.6))
        low_a=(a>a.quantile(.4))&(a<=a.quantile(.7))
    labels=pd.Series('other',index=u.index)
    labels.loc[low_u&low_a]='neither'
    labels.loc[big_u&low_a]='U'
    labels.loc[low_u&big_a]='A'
    labels.loc[big_u&big_a]='both'
    return labels

def reconstruct(peaks,gen,eligible,samples):
    rotations=read(D/'rotations.tsv')
    splits=read(D/'splits.tsv').set_index('split')
    assert len(rotations)==24 and len(splits)==36
    computed={}
    records=[]
    all_markers={k:set(samples.date[(samples.mark==k)&samples.age.eq('adult')]) for k in MK}
    for rec in rotations.itertuples():
        select={k:splits.loc[rec.split,k+'_sel'].split('|') for k in MK}
        roles=[set(sum(select.values(),[])),{rec.cal_ub,rec.cal_ac},{rec.test_ub,rec.test_ac}]
        assert sum(map(len,roles))==len(set.union(*roles))
        for k in MK:
            ds=set(select[k]+[getattr(rec,'cal_'+k),getattr(rec,'test_'+k)])
            assert ds==all_markers[k]
        for rule in ['group','rank']:
            for method in ['depth','plot','geo','plot_geo']:
                key=(rec.split,method,rule)
                if key in computed:continue
                x=build_groups(gen,eligible,select,method,rule)
                x=x[peaks.loc[x.index,'main']]
                computed[key]=x
                old=computed[rec.split,'depth',rule]
                if rule=='rank' and method=='plot_geo':assert x.equals(computed[rec.split,'geo',rule])
                records.append(dict(split=rec.split,rule=rule,method=method,total=len(x),classified=x.ne('other').sum(),
                                changed_vs_depth=x.ne(old).sum(),**x.value_counts().to_dict()))
    size=pd.DataFrame(records)
    write(size,'scale_screens.tsv')
    print(size.groupby(['rule','method']).mean(numeric_only=True).round(2).to_string())
    return computed,rotations

if __name__=='__main__':
    versions()
    peaks,d=centers()
    y,gen,eligible,samples=signal(peaks)
    computed,rotations=reconstruct(peaks,gen,eligible,samples)
