# investigations/polycomb/code/marker_regions.py
"""Reconstruct the reported autosomal H3K27me1 gain intervals and overlap with other mark calls."""
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from helpers import AUTO,COLUMNS,CONS,DPA,FA,TAB,bed,counts,find_overlaps,hash_file,read,write
from mask_intervals import Hidden,get_mask
from peak_support import build

MARKS={'adult':'K27me3','ac':'K27ac','ub':'K119ub'}
N={'adult':4,'ac':5,'ub':6}
STRATA=['ctrl','mut']


def basis():
    original=read(TAB/'coding_references.tsv.gz')
    x=original[original.reported].copy().reset_index(drop=True)
    labels=read(TAB/'h3k27me1_autosomes.tsv.gz')
    ids=['both_unique','M25_gene','M25_id','both_multi','neither_annotation']
    assert labels.tested.all() and len(labels)==len(x)==19633
    d=x.merge(labels[[*COLUMNS,*ids]],on=COLUMNS,how='inner',validate='1:1')
    assert d.id.equals(x.id) and d.both_unique.sum()==12101
    assert d.up.sum()==441 and d.down.sum()==339 and not (d.up&d.down).any()
    assert d.chrom.isin(AUTO).all() and np.all(d.gene_bp==d.end-d.start)
    assert np.all(counts(d,d)==1)
    d['class']=np.select([d.up,d.down],['gain','loss'],default='other')
    d['ln_bp']=np.log(d.gene_bp)
    d['ln_transcripts']=np.log(d.n_tx)
    d['coding']=d.coding_member.astype(float)
    mask=get_mask()
    invisible=np.zeros(len(d),dtype='i8')
    gc=np.zeros_like(invisible)
    unresolved=np.zeros_like(invisible)
    cg=np.zeros_like(invisible)
    with pysam.FastaFile(str(FA)) as ref:
        for c,idx in d.groupby('chrom').indices.items():
            chrom=ref.fetch(c)
            start=d.start.to_numpy()[idx]
            end=d.end.to_numpy()[idx]
            invisible[idx]=Hidden(mask[c]).covered(start,end)
            for i,a,b in zip(idx,start,end,strict=True):
                seq=chrom[a:b]
                assert len(seq)==d.gene_bp.iat[i]
                gc[i]=seq.count('C')+seq.count('G')
                cg[i]=chrom[a:b+1].count('CG')
                unresolved[i]=seq.count('N')
    d['hidden']=invisible/d.gene_bp
    d['gc']=gc/d.gene_bp
    d['cg']=cg/d.gene_bp
    d['unresolved']=unresolved/d.gene_bp
    assert (d.hidden+d.unresolved<=1).all() and d.gc.between(0,1).all()
    print('assembled',d.groupby('class')[['gene_bp','hidden','gc','cg','coding']].median().to_string(),flush=True)
    return d


def intervals(d,track,name):
    assert not track.duplicated(COLUMNS).any() and (track.end>track.start).all()
    assert np.all(counts(track,track)==1)
    i,j=find_overlaps(d,track).T
    v=np.minimum(d.end.to_numpy()[i],track.end.to_numpy()[j])-np.maximum(d.start.to_numpy()[i],track.start.to_numpy()[j])
    assert (v>0).all()
    matched=np.bincount(i,weights=v,minlength=len(d))
    n=np.bincount(i,minlength=len(d))
    assert (matched<=d.gene_bp).all()
    np.testing.assert_array_equal(matched>0,n>0)
    d[name+'_bp']=matched.astype('i8')
    d[name+'_fraction']=matched/d.gene_bp
    d[name+'_number']=n
    d[name+'_any']=matched>0


def run():
    d=basis()
    records=[];files=[];tables={}
    for tag,name in [*MARKS.items(),('ub4','K119ub')]:
        suffix='_v3' if tag=='ub4' else ''
        sheet=DPA/f'samplesheets/{name}samples_instance{suffix}.csv'
        meta=pd.read_csv(sheet,encoding='utf-8-sig')
        roster=4 if tag=='ub4' else N[tag]
        assert len(meta)==2*roster and not meta.duplicated(['Replicate','Condition']).any()
        files.append(sheet)
        for gt in STRATA:
            chosen=meta[meta.Condition.eq(gt)]
            assert len(chosen)==roster
            if tag=='ub4':
                assert sorted(chosen.Replicate)==[3,4,5,6]
            source=[Path(k) for k in chosen.Peaks]
            target=CONS/f'Epi/{name}_{gt}{suffix}.bed'
            files.extend([target,*source])
            archived=bed(target).sort_values(COLUMNS).reset_index(drop=True)
            # Control and mutant are tested separately. Keep every threshold
            # audit even if a particular old set does not match the reconstruction.
            candidates=[2,3] if tag.startswith('ub') else [2]
            for n in candidates:
                test=build(source,n).sort_values(COLUMNS).reset_index(drop=True)
                exact=pd.MultiIndex.from_frame(archived).isin(pd.MultiIndex.from_frame(test)).sum()
                rec=dict(mark=tag,group=gt,sheet=sheet,consensus=target,files=len(source),
                         required=n,reported=len(archived),rebuilt=len(test),exact=int(exact),
                         identical=archived.equals(test))
                records.append(rec)
                print(rec,flush=True)
            tables[tag,gt]=archived[archived.chrom.isin(AUTO)].copy().reset_index(drop=True)
            intervals(d,tables[tag,gt],tag+'_'+gt)
    for gt in STRATA:
        for marker in ['ub','ub4']:
            cols=[f'{tag}_{gt}_any' for tag in ['adult','ac',marker]]
            flags=d[cols].sum(axis=1)
            d[f'{marker}_{gt}_none']=flags.eq(0)
            d[f'{marker}_{gt}_all']=flags.eq(3)
            cover=[f'{tag}_{gt}_fraction' for tag in ['adult','ac',marker]]
            d[f'{marker}_{gt}_all_below_10pct']=d[cover].max(axis=1).lt(.1)
    keys=['class','id','both_unique','M25_gene','chrom','start','end','Fold','FDR']
    fields=[k for k in d.columns if k.endswith(('_any','_none','_all','_all_below_10pct'))]
    print('locus counts',d.groupby('class')[fields].sum().T.to_string())
    print('examples',d[d.M25_gene.isin(['Reck','Plxnb1','Elovl2','Syt1'])][keys+fields].to_string(index=False))
    sources=pd.DataFrame([dict(path=f,size=f.stat().st_size,sha=hash_file(f)) for f in sorted(set(files))])
    write(sources,TAB/'marker_region_sources.tsv')
    write(pd.DataFrame(records),TAB/'marker_consensus_audit.tsv')
    write(d,TAB/'marker_regions.tsv.gz')


if __name__=='__main__':
    run()
