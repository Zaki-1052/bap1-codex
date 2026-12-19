# investigations/polycomb/code/takei_reference.py
"""Construct the mm10 tissue mapping and five Takei profiles using explicit cell and bin keys."""
import ast
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pysam

from helpers import AUTO, FA, TAB, hash_file, read, write
from takei_sources import STUDY
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

KEY='200kb name'
TYPE={'0+1':'Granule','2':'Bergmann','4':'MLI1','6+11':'Purkinje','7':'MLI2+PLI'}
EXPECTED={'Granule':(1075,1261),'Bergmann':(187,331),'Purkinje':(58,70),'MLI1':(90,173),'MLI2+PLI':(27,61)}
MEDIAN=STUDY/'median.parquet'
FRACTION=STUDY/'fraction.parquet'
CROSSWALK=STUDY/'bins.parquet'
LOCI=STUDY/'loci.parquet'


def roster():
    records=read(TAB/'takei_sources.tsv')
    for r in records.itertuples(index=False):
        assert hash_file(STUDY/r.file)==r.sha256
    spec=json.loads((STUDY/'peaks.ipynb').read_text())
    # Inspect author source as text, without running any downloaded code.
    def assignment(name,i):
        code=''.join(spec['cells'][i]['source'])
        for x in ast.parse(code).body:
            if isinstance(x,ast.Assign) and isinstance(x.targets[0],ast.Name) and x.targets[0].id==name:
                return ast.literal_eval(x.value)
        raise ValueError((name,i))
    assert dict(zip(assignment('leidens1',5),assignment('cell_types1',5),strict=True))==TYPE
    preferred=assignment('select_markers',8)
    assert 'H3K27me2' in preferred and 'H3K27me3' in preferred and 'H3K36me2' not in preferred
    cells=pd.read_csv(STUDY/'clustering.csv')
    assert not cells.duplicated(['rep','fov','cellID']).any()
    cells=cells.loc[cells.doublet.eq(0)].copy()
    assert len(cells)==4015
    translation={int(i):label for k,label in TYPE.items() for i in k.split('+')}
    cells['cell_type']=cells.leiden.map(translation).fillna('outside_ensemble')
    samples=cells.groupby(['cell_type','leiden','rep','fov']).size().reset_index(name='n')
    counts=samples.groupby(['cell_type','rep']).n.sum().unstack()
    for name,value in EXPECTED.items():
        np.testing.assert_array_equal(counts.loc[name],value)
    write(samples,TAB/'takei_cells.tsv')
    print(counts.to_string(),flush=True)
    labels=pd.read_excel(STUDY/'imaging.xlsx')
    assert labels.Target.is_unique and len(labels)==54
    assert set(labels.Channel)=={1,2} and labels.HybCycle.nunique()==27
    labels['selected_notebook']=labels.Target.isin(preferred)
    write(labels,TAB/'takei_markers.tsv')
    print('marker overlap with selected notebook list',labels.selected_notebook.sum(),'of',len(labels))
    return preferred


def loci():
    x=pd.read_csv(STUDY/'annotation.csv')
    assert x.name.is_unique and len(x)==100049 and set(x.chrom)==set(AUTO+['chrX'])
    assert (x.end-x.start).eq(25000).all() and x.start.mod(25000).eq(0).all()
    assert not x.duplicated(['chrom','start']).any()
    assert x.start.floordiv(200000).equals(x['200kb bin'])
    assert x[KEY].equals(x.chrom+'-g'+x['200kb bin'].astype(str))
    x=x.rename(columns={'name':'locus','200kb name':'bin_id','100kb name':'bin100'})
    g=x.groupby('bin_id').agg(observed_start=('start','min'),observed_end=('end','max'),n_loci=('locus','size'))
    assert len(g)==12606 and g.n_loci.max()==8
    z=pd.read_csv(STUDY/'bin_metadata.csv').rename(columns={KEY:'bin_id','start':'source_start','end':'source_end'})
    assert z.bin_id.is_unique and g.index.isin(z.bin_id).all()
    metadata=z[['bin_id','chrom','source_start','source_end','pct_gc']].set_index('bin_id')
    first=pd.read_csv(STUDY/'leiden_0+1.csv',usecols=[KEY,'start']).rename(columns={KEY:'bin_id','start':'median_start'})
    assert first.bin_id.is_unique and len(first)==12562
    y=first.join(g,on='bin_id',validate='1:1').join(metadata,on='bin_id',validate='1:1')
    assert y.source_start.equals(y.median_start)
    assert y.n_loci.notna().all() and y.n_loci.eq(8).sum()==12303
    y['start']=y.bin_id.str.split('-g').str[1].astype(int)*200000
    assert (y.observed_start>=y.start).all()
    with pysam.FastaFile(str(FA)) as ref:
        lengths=dict(zip(ref.references,ref.lengths,strict=True))
        y['end']=np.minimum(y.start+200000,y.chrom.map(lengths))
        assert (y.end>=y.observed_end).all() and (y.start>=0).all()
        assert ((y.source_start>=y.start)&(y.source_start<y.end)).all()
    assert not y.duplicated(['chrom','start']).any()
    y['autosome']=y.chrom.isin(AUTO)
    y['complete']=y.n_loci.eq(8)
    assert ((y.start==y.observed_start)&(y.end==y.observed_end))[y.complete].all()
    x['in_medians']=x.bin_id.isin(y.bin_id)
    y['probe_bp']=y.n_loci*25000
    y['probe_fraction']=y.probe_bp/(y.end-y.start)
    assert y.probe_fraction.le(1).all()
    y=y[['bin_id','chrom','start','end','n_loci','probe_bp','probe_fraction','autosome','complete',
         'observed_start','observed_end','source_start','source_end','pct_gc']]
    x=x[['locus','chrom','start','end','bin_id','bin100','paint','in_medians']]
    print('probe slots',len(x),'bins',len(g),'retained',len(y),'autosomal',y.autosome.sum(),
          'all probes in autosomal bins',y[y.autosome].complete.sum(),flush=True)
    print('source boundary deviations',y.start.ne(y.source_start).sum(),y.end.ne(y.source_end).sum(),flush=True)
    print('actual outer probe deviations',y.start.ne(y.observed_start).sum(),y.end.ne(y.observed_end).sum(),flush=True)
    write(y,TAB/'takei_bins.tsv.gz')
    y.to_parquet(CROSSWALK,index=False,compression='zstd')
    x.to_parquet(LOCI,index=False,compression='zstd')
    return y


def assemble(y,selected):
    zcols=['bin_id','chrom','start','end','n_loci','complete','autosome']
    median=[];fractions=[];summary=[]
    for cluster,cell in TYPE.items():
        a=pd.read_csv(STUDY/f'leiden_{cluster}.csv')
        b=pd.read_csv(STUDY/(cell.lower()+'.csv'))
        c=pd.read_csv(STUDY/('edge_'+cell.lower()+'.csv'))
        assert a[KEY].equals(y.bin_id) and a.start.equals(y.source_start)
        assert a[KEY].equals(c[KEY]) and a.start.equals(c.start)
        assert c.chrom.equals(y.chrom) and b[KEY].is_unique
        assert len(c)==len(y) and a[KEY].isin(b[KEY]).all()
        n_missing=len(b)-len(y)
        b=b.set_index(KEY).loc[y.bin_id].reset_index(drop=True)
        assert set(b.columns)==set(a.columns)-{KEY,'start','trans_score'}
        assert b.min().min()>=0 and b.max().max()<=1
        cols=list(b.columns)
        assert set(selected)<=set(cols)
        assert np.isfinite(a[cols].to_numpy()).all()
        assert np.isfinite(b.to_numpy()).all()
        assert a.n_rad_score.between(0,1).all()
        assert (a['n_per_dist(um)']>=0).all()
        assert c.total_counts.min()>0
        extra=[]
        for v in [.1,.2,.3,.4,.5]:
            tag=f'frac_{v}'
            assert c[tag].between(0,1).all()
            np.testing.assert_allclose(c[tag],c[f'larger_then_{v}']/c.total_counts,atol=1e-12)
            extra.append(tag)
        assert (np.diff(c[extra].to_numpy(),axis=1)>=-1.e-12).all()
        prefix=y[zcols].assign(cell_type=cell,cluster=cluster)
        observed=pd.concat([prefix,a[cols+['trans_score']]],axis=1)
        observed['edge_total']=c.total_counts
        for tag in extra:
            observed['edge_'+tag]=c[tag]
        median.append(observed)
        fractions.append(pd.concat([prefix,b],axis=1))
        for k in cols:
            eligible=b[k]*c.total_counts
            exact=np.isclose(eligible,np.rint(eligible),rtol=0,atol=1e-6)
            summary.append(dict(cell_type=cell,marker=k,notebook=k in selected,n=len(a),
                     n_fraction_only=n_missing,median_z=a[k].median(),iqr=a[k].quantile(.75)-a[k].quantile(.25),
                     median_fraction=b[k].median(),n_consistent_denominator=exact.sum(),
                     rho=a[k].corr(b[k],method='spearman') if b[k].nunique()>1 and a[k].nunique()>1 else np.nan))
        print(cell,'z and fraction rows',len(a),len(b),'sites',c.total_counts.sum(),
              'missing trans_score',a.trans_score.isna().sum(),flush=True)
    all_data=pd.concat(median,ignore_index=True)
    assert len(all_data)==12562*5 and not all_data.duplicated(['bin_id','cell_type']).any()
    frac=pd.concat(fractions,ignore_index=True)
    assert frac.bin_id.equals(all_data.bin_id) and frac.cell_type.equals(all_data.cell_type)
    all_data.to_parquet(MEDIAN,index=False,compression='zstd')
    frac.to_parquet(FRACTION,index=False,compression='zstd')
    notes=pd.DataFrame(summary)
    write(notes,TAB/'takei_marker_summary.tsv')
    print(notes[notes.cell_type.eq('Granule')].round(4).to_string(index=False))
    products=[CROSSWALK,LOCI,MEDIAN,FRACTION]
    for table,path in zip([all_data,frac],[MEDIAN,FRACTION],strict=True):
        d=pd.read_parquet(path,use_threads=False)
        assert d.equals(table)
    write(pd.DataFrame([dict(path=p,bytes=p.stat().st_size,sha=hash_file(p)) for p in products]),
          TAB/'takei_retained.tsv')


if __name__=='__main__':
    preferred=roster()
    bins=loci()
    assemble(bins,preferred)
