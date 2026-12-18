# investigations/valleys/fragments.py
"""Count pre-aligned chromatin library fragments at both DNA summit panels, independent of the marker shifts."""
import sys,json
from reference import *
sys.path.insert(0,str(R/'investigations/fragments'))
from recount import count_intervals

LOCAL=R/'investigations/fragments/results'
POLY=R/'investigations/polycomb/results'
FRAGS=W/'retained/fragments'
PC=W/'retained/polycomb'
RAW=KEEP/'raw'
UPPER=R/'investigations/masking/results/full'
ASSAYS={'H3K27ac_early':8,'H3K27ac_late':10,'ATAC_late':12,'H3K27me3_early':8,'H3K27me3_late':8,'H3K4me3_late':7,
        'H3K27me1_late':8,'H2AK119ub_late':12}
START=['H3K27ac_early','H3K27ac_late','ATAC_late','H3K27me3_early','H3K27me3_late','H3K4me3_late']


def lookup(r,method):
    label=r.public_name;acc=r.run_accession
    if method=='full':
        p=W/'retained/masking/fragments'/(acc+'.parquet')
        q=UPPER/(acc+'_complete.json')
        k='sha256'
    elif r.assay in ('H3K27ac_early','ATAC_late'):
        p=FRAGS/'original'/(label+'.parquet')
        q=LOCAL/(label+'_bam.json')
        k='sha256'
    elif r.assay=='H3K27me3_early':
        p=PC/'bam_fragments'/(label+'.parquet')
        q=POLY/(label+'_BAM.json')
        k='product_sha'
    elif r.assay=='H3K27me3_late':
        p=PC/'fragments'/(acc+'.parquet')
        q=POLY/(acc+'_aligned.json')
        k='hash'
    else:
        p=FRAGS/(acc+'.parquet')
        q=LOCAL/(acc+'_complete.json')
        k='sha256'
    z=json.loads(q.read_text())
    found=[z[key] for key in ['label','name','sample'] if key in z]
    assert found==[label] and ('accession' not in z or z['accession']==acc),(found,label)
    return p,z[k],z['autosomes'],z['mapq30']


def read_one(r,x,method):
    file,digest,n,high=lookup(r,method)
    base=RAW/(r.run_accession+'_'+method)
    table=base.with_suffix('.parquet')
    complete=base.with_suffix('.json')
    h=hash_file(Path(__file__))
    anchor=hash_file(OTHER/'anchors.tsv.gz')
    if complete.exists():
        info=json.loads(complete.read_text())
        assert info['source']==digest and info['product']==hash_file(table)
        assert info['script']==h and info['anchors']==anchor
        return info
    assert hash_file(file)==digest
    d=pd.read_parquet(file,columns=['ch','left','span','mapq'],use_threads=False)
    assert len(d)==n and (d.mapq>=30).sum()==high
    local=[];qc=[]
    for c in AUTO:
        sub=d[d.ch.eq(int(c[3:]))]
        idx=np.flatnonzero(x.chrom.eq(c))
        vals,depth=count_intervals(sub,x.center.values[idx],3172+int(c[3:]))
        local.append(pd.DataFrame(vals,index=idx))
        qc.append(depth)
    t=pd.concat(local).sort_index()
    assert x.index.equals(t.index)
    units=pd.DataFrame(qc).sum()
    assert units.proper==n and units.q30==high
    key=x[['panel','row','chrom','center']].copy()
    out=pd.concat([key,t],axis=1)
    out.to_parquet(table,index=False,compression='zstd')
    assert len(pd.read_parquet(table,columns=['row']))==len(x)
    info=dict(assay=r.assay,stage='adult' if r.assay.endswith('late') else 'P12',name=r.public_name,
           sample=r.run_accession,age=r.age,collection=r.collection_date,sex=r.sex,
           gt='ctrl' if r.xml_title.endswith('control') else 'mut',assembly=method,
           file=str(file),source=digest,product=hash_file(table),script=h,anchors=anchor,**units.to_dict())
    temp=complete.with_suffix('.pending')
    temp.write_text(json.dumps(info,indent=2))
    temp.replace(complete)
    print(r.public_name,n,high,units.unique,info['product'],flush=True)
    return info


def main():
    p=ArgumentParser()
    p.add_argument('set',choices=['base','me1','ub','full_ac','full_ub'])
    q=p.parse_args().set
    mode='full' if q.startswith('full') else 'lab'
    assays={'base':START,'me1':['H3K27me1_late'],'ub':['H2AK119ub_late'],
            'full_ac':['H3K27ac_late'],'full_ub':['H2AK119ub_late']}[q]
    RAW.mkdir(exist_ok=True)
    records=read(LOCAL/'public_metadata.tsv')
    records['assay']=records.xml_title.str.replace('_(control|mutant)$','',regex=True)
    x=read(OTHER/'anchors.tsv.gz')
    rows=[]
    for name in assays:
        t=records[records.assay.eq(name)]
        assert len(t)==ASSAYS[name] and all(t.xml_title.str.endswith(('control','mutant')))
        for r in t.itertuples():rows.append(read_one(r,x,mode))
    m=pd.DataFrame(rows)
    print(m.groupby(['assay','gt']).size())
    write(m,TAB/f'fragments_{q}.tsv')


if __name__=='__main__':main()
