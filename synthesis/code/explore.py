# synthesis/code/explore.py
"""Build an offline gene viewer with the actual library measurements at 5 kb."""
import base64
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parents[1]
ROOT=HERE.parent
SOURCE=ROOT/'investigations/gene_contacts/results'
OUT=HERE/'genes.html'
COORD=['chrom','start','gene']
INPUTS={}

def load(path):
    rel=path.relative_to(ROOT).as_posix()
    with path.open('rb') as f:
        INPUTS[rel]=hashlib.file_digest(f,'sha256').hexdigest()
    if path.suffix=='.parquet':
        return pd.read_parquet(path,use_threads=False)
    return pd.read_table(path)

def assemble():
    samples=load(ROOT/'investigations/acquisition/results/libraries.tsv')
    assert samples.offset.tolist()==list(range(16))
    base=load(SOURCE/'scale_input.parquet')
    g=load(SOURCE/'scale_genes.parquet').query("local=='ac20' and mass=='equal'").set_index('gene')
    st=load(SOURCE/'states.parquet')
    loc=load(SOURCE/'grid.parquet')
    weights=load(SOURCE/'scale_weights.parquet').query("reference=='ac20'").reset_index(drop=True)
    other=load(SOURCE/'secondary.parquet')
    annotations=load(ROOT/'results/core/genes.tsv.gz').set_index('gene_id')
    assert other[COORD].equals(base[COORD]) and weights[COORD].equals(base[COORD])
    assert annotations.index.is_unique and g.index.is_unique
    data=base[COORD+['ac20','adult_gc']].merge(loc,on=COORD,how='left',validate='one_to_one')
    features=['d_adult_ub','d_adult_ac','d_adult_atac','d_adult_me3']
    data=data.merge(st[COORD+['gene_id','name','ar_lfc','rna_exact']+features],on=COORD,how='left',validate='one_to_one')
    assert data[COORD].equals(base[COORD]) and (data.start%5000==0).all()
    data['offset']=data.start//5000
    data['tier']=np.sign(weights.within)
    data['P20']=np.exp2(data.ac20)-.05
    data['P21']=np.log2((other.P21_IP+.01)/(other.P21_input+.01))
    data=data.sort_values(['name','start']).reset_index(drop=True)
    fields=['offset','n','tier','P20','P21',*features]+[f'{k}{i}' for k in 'MHT' for i in range(16)]
    assert len(fields)==57
    # Each row uses 57 IEEE-754 floats, 228 bytes or 304 Base64 characters. The
    # original bin percentages are exactly representable in single precision.
    a=data[fields].to_numpy('f8')
    packed=a.astype('<f4')
    assert np.isfinite(packed).all() and np.array_equal(packed[:,9:],a[:,9:])
    np.testing.assert_allclose(packed[:,:9],a[:,:9],rtol=1e-6,atol=1e-7)
    assert len(data)==62567 and data.name.nunique()==data.gene.nunique()==len(g)==2922
    rows=[]
    bio=packed[:,9:].astype('f8').reshape(-1,3,16)
    assert np.min(bio[:,0]+bio[:,1])>0
    for name,group in data.groupby('name',sort=False):
        row=group.iloc[0]
        gene=int(row.gene)
        orig=annotations.loc[row.gene_id]
        assert orig['name']==name and orig.chrom==row.chrom and orig.gene_type=='protein_coding'
        assert group.gene.nunique()==1 and group.gene_id.nunique()==1 and group.ar_lfc.nunique(dropna=False)==1
        assert orig.start<=group.start.min() and orig.end>=group.start.max()+5000
        assert np.all(np.diff(group.index)==1) and np.all(np.diff(group.start)>0)
        assert (group.tier==1).sum()==(group.tier==-1).sum()==len(group)//5
        assert group.loc[group.tier==1,'ac20'].min()>group.loc[group.tier==-1,'ac20'].max()
        u=group.index
        idx={tag:group.index[group.tier==j] for tag,j in [('high',1),('low',-1)]}
        vals={'symbol':name,'gene_id':row.gene_id,'chrom':row.chrom,'start':int(orig.start),'end':int(orig.end),
              'strand':orig.strand,'gene':gene,'bins':len(u),'row':int(u.min()),'fifth':int(g.at[gene,'ac20_q']),
              'n_per_tail':len(u)//5,'CPM_granule':float(np.exp2(row.adult_gc)-.5),
              'gene_RNA_adult_log2fc':float(row.ar_lfc) if pd.notna(row.ar_lfc) else None,
              'rna_version_equal':bool(row.rna_exact)}
        for j,k in enumerate('MHTF'):
            x=bio[:,j,:] if j!=3 else None
            def at(y):
                if x is not None:
                    return x[y]
                return 100*bio[y,1]/(bio[y,0]+bio[y,1])
            for age,b in [('adult',8),('P12',0)]:
                marks={}
                for region,ii in [('all',u),*idx.items()]:
                    values=at(ii)[:,b:b+8].mean(0)
                    marks[region]=(values[4:]-values[:4]).mean()
                    vals[f'{age}_{k}_{region}']=float(marks[region])
                vals[f'{age}_{k}_gap']=float(marks['high']-marks['low'])
                recorded=g.at[gene,k+('_P12' if b==0 else '')]
                if abs(vals[f'{age}_{k}_gap']-recorded)>1e-8:
                    raise ValueError((name,k,age,vals[f'{age}_{k}_gap'],recorded))
        rows.append(vals)
    labels=['symbol','gene_id','chrom','start','end','strand','gene','bins','row','fifth','n_per_tail',
            'CPM_granule','gene_RNA_adult_log2fc','rna_version_equal','adult_H_gap','adult_T_gap']
    summary=pd.DataFrame(rows)
    summary.to_csv(HERE/'data/gene_index.tsv.gz',sep='\t',index=False,na_rep='NA',float_format='%.11g',
                   compression={'method':'gzip','mtime':0})
    lookup=[{k:v[k] for k in labels} for v in rows]
    meta={'genes':lookup,'libraries':samples.sample_id.tolist(),'fields':fields,'stride':304}
    archive=base64.b64encode(packed.tobytes()).decode('ascii')
    assert len(archive)==304*len(data)
    print('Verified coordinates, measures, rankings and all',len(rows)*8,'gene contrasts')
    return meta,archive

def build():
    meta,archive=assemble()
    frame=(Path(__file__).with_name('explore.html.in')).read_text()
    small=json.dumps(meta,separators=(',',':'),ensure_ascii=True,allow_nan=False).replace('<','\\u003c')
    result=frame.replace('@@LIBRARY@@',small).replace('@@RECORDS@@',archive)
    assert '@@' not in result and len(result)>len(archive)
    OUT.write_text(result)
    (HERE/'data/gene_sources.sha256').write_text(''.join(f'{v}  {k}\n' for k,v in sorted(INPUTS.items())))
    print(OUT.name,len(result),hashlib.sha256(OUT.read_bytes()).hexdigest())

if __name__=='__main__':
    build()
