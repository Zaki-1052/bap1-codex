# investigations/polycomb/code/takei_spots.py
"""Stream the deposited single-spot tables and preserve biological replicate and field identities."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import tarfile

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.csv as csvio
import pyarrow.parquet as pq

from helpers import TAB, hash_file, write
from takei_archive import verified, note
from takei_reference import STUDY, TYPE, LOCI, CROSSWALK
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

SPOTS=STUDY/'spots'
SPOTS.mkdir(exist_ok=True)
MARKS=['H3K27me2','H3K27me3','H3K27ac','H3K9me3','H4K20me3','LaminB1','H3K4me3',
       'RNAPIISer5-P','SF3A66','RYBP','mH2A1','H3K4me2','RNAPIISer2-P','MajSat','H3','H3K9me2',
       'H3K36me2','H3K36me3','RING1B','H2AK119u1','EZH2','JARID2','SUZ12','BRD4']
MEASUREMENTS=['n_rad_score','n_per_dist(um)']
XYZ=['x_um','y_um','z_um']
IDS=['rep','fov','cellID']
COLUMNS=IDS+['name','chrom','dbscan_ldp_nbr_allele']+XYZ+MARKS+MEASUREMENTS
CELLS={int(k):cell for key,cell in TYPE.items() for k in key.split('+')}


def input_tables(rep):
    cells=pd.read_csv(STUDY/'clustering.csv')
    assert not cells.duplicated(IDS).any()
    cells=cells[cells.rep.eq(rep)]
    a=pd.read_parquet(LOCI,use_threads=False)
    b=pd.read_parquet(CROSSWALK,use_threads=False)
    assert len(a)==a.locus.nunique()==100049 and len(b)==b.bin_id.nunique()==12562
    a['bin_number']=pd.Index(b.bin_id).get_indexer(a.bin_id)
    assert a.in_medians.equals(a.bin_number.ge(0))
    return cells,a


def field(entry,archive,rep,fov,cells,loci,pilot):
    # Commit one FOV, including content hashes and a census of all dropped cell IDs.
    target=SPOTS/f'rep{rep}_field{fov}.parquet'
    proof=target.with_suffix('.json')
    code=hash_file(Path(__file__))
    source=hash_file(note(f'rep{rep}'))
    if not pilot and proof.is_file():
        qc=json.loads(proof.read_text())
        assert qc['source']==source and qc['code']==code and qc['sha']==hash_file(target)
        print('verified prior',target,qc['rows'],flush=True)
        return qc
    if shutil.disk_usage(SPOTS).free<60*1024**3:
        raise RuntimeError('protect disk space')
    stream=archive.extractfile(entry)
    heading=next(csv.reader([stream.readline().decode().strip()]))
    assert len(heading)==len(set(heading)) and set(COLUMNS)<=set(heading)
    print('member',entry.name,'bytes',entry.size,'fields',len(heading),flush=True)
    types={'rep':pa.int32(),'fov':pa.int32(),'cellID':pa.int32(),'name':pa.string(),
           'chrom':pa.string(),'dbscan_ldp_nbr_allele':pa.float64()}
    types.update({k:pa.float64() for k in MEASUREMENTS+XYZ+MARKS})
    reader=csvio.open_csv(stream,read_options=csvio.ReadOptions(use_threads=False,block_size=32*1024**2,
            column_names=heading),convert_options=csvio.ConvertOptions(column_types=types,include_columns=COLUMNS))
    chosen=cells[cells.fov.eq(fov)].copy()
    assert len(chosen)>0 and chosen.cellID.is_unique
    known=chosen.set_index('cellID')
    genome=pd.Index(loci.locus)
    chroms=loci.chrom.to_numpy()
    intervals=loci.bin_number.to_numpy()
    trace=[]
    seen=set()
    total=0
    saved=0
    writer=None
    missing={k:0 for k in MEASUREMENTS+XYZ+MARKS}
    try:
        for cycle,batch in enumerate(reader):
            x=batch.to_pandas(use_threads=False)
            assert x.rep.eq(rep).all() and x.fov.eq(fov).all()
            assert x.cellID.notna().all() and x.name.notna().all()
            seen.update(x.cellID.unique())
            total+=len(x)
            # Keep the complete census before restricting to the published singlet labels.
            panel=x.cellID.map(known.leiden)
            doublet=x.cellID.map(known.doublet)
            select=doublet.eq(0).to_numpy()
            d=x[select].copy().reset_index(drop=True)
            d['leiden']=panel[select].to_numpy(dtype='i2')
            d['locus_index']=genome.get_indexer(d.name).astype('i4')
            if not d.locus_index.ge(0).all():
                raise ValueError(('unmapped spot label',d[d.locus_index.lt(0)].name.value_counts().head()))
            np.testing.assert_array_equal(chroms[d.locus_index],d.chrom)
            d['bin_number']=intervals[d.locus_index].astype('i4')
            record=dict(n=len(x),unassigned=doublet.isna().sum(),doublet=doublet.eq(1).sum(),kept=len(d),
                        absent_bin=d.bin_number.lt(0).sum(),typed=d.leiden.isin(CELLS).sum())
            assert record['unassigned']+record['doublet']+record['kept']==record['n']
            trace.append(record)
            saved+=len(d)
            for k in missing:
                missing[k]+=int(d[k].isna().sum())
            if pilot:
                print('pilot',record,'missing',missing,'leiden',d.leiden.value_counts().to_dict(),flush=True)
                print(d[IDS+['locus_index','bin_number','name','chrom','n_rad_score','n_per_dist(um)']].head().to_string(index=False))
                if cycle==1:
                    return None
                continue
            if d.empty:
                continue
            # Signal intensities are reported at approximately 5 significant figures.
            # Keep radial values at double precision for geometric threshold checks.
            columns=IDS+['leiden','locus_index','bin_number','dbscan_ldp_nbr_allele']+XYZ+MARKS+MEASUREMENTS
            d[XYZ+MARKS]=d[XYZ+MARKS].astype('f4')
            t=pa.Table.from_pandas(d[columns],preserve_index=False)
            if writer is None:
                writer=pq.ParquetWriter(target,t.schema,compression='zstd',
                         use_dictionary=[*IDS,'leiden','bin_number','dbscan_ldp_nbr_allele'])
            writer.write_table(t)
            if cycle%20==0:
                print('processed',fov,cycle,total,saved,flush=True)
    finally:
        if writer is not None:
            writer.close()
    assert not pilot and saved==pq.ParquetFile(target).metadata.num_rows
    absent=set(known.index[known.doublet.eq(0)])-seen
    sums=pd.DataFrame(trace).sum().to_dict()
    qc=dict(rep=rep,fov=fov,source=source,code=code,file=target.name,member=entry.name,source_bytes=entry.size,
            rows=saved,bytes=target.stat().st_size,sha=hash_file(target),
            cells_seen=len(seen),n_filtered=int(known.doublet.eq(0).sum()),missing_cells=[int(v) for v in sorted(absent)],
            **{k:int(v) for k,v in sums.items()},missing=missing)
    print('completed',qc,flush=True)
    proof.write_text(json.dumps(qc,indent=2))
    return qc


def run(rep,pilot):
    cells,loci=input_tables(rep)
    path=verified(f'rep{rep}')
    rows=[]
    with tarfile.open(path,mode='r|gz',bufsize=4*1024**2) as archive:
        for entry in archive:
            if not entry.isfile():
                continue
            name=Path(entry.name).name
            if name.startswith('._') or name=='.DS_Store':
                print('metadata entry',name,entry.size,flush=True)
                continue
            match=re.fullmatch(r'cerebellum_rep(\d+)_pos(\d+)\.csv',name)
            if not match:
                raise ValueError(('unrecognized file',entry.name,entry.size))
            assert int(match[1])==rep
            fov=int(match[2])
            result=field(entry,archive,rep,fov,cells,loci,pilot)
            if pilot:
                return
            rows.append(result)
    q=pd.DataFrame(rows)
    assert q.fov.is_unique and set(q.fov)==set(cells.fov)
    write(q.drop(columns='missing'),TAB/f'takei_spots_rep{rep}.tsv')
    write(pd.DataFrame([{**r['missing'],'rep':rep,'fov':r['fov']} for r in rows]),TAB/f'takei_spots_na_rep{rep}.tsv')
    print('sum',q[['rows','n','cells_seen','n_filtered','kept','typed','absent_bin']].sum().to_string(),flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('rep',type=int,choices=[1,2])
    a.add_argument('--pilot',action='store_true')
    args=a.parse_args()
    run(args.rep,args.pilot)
