# investigations/masking/ub_archive.py
"""Stage one normalized archive once for both alignments.

Only the private scratch tree is shared. Conversion, trimming and Bowtie 2
are the same as in align.py. A checkpoint protects the slower conversion
when the process is interrupted during fastp. Unmasked alignment is a
separate remap.py call on the same immutable trimmed mates.
"""
import share_trim
from remap import align, read, hash_file, RECORD, META, W, Path, json, shutil, ArgumentParser

ACCESSIONS=['SRR37101567','SRR37101575','SRR37101566']
original_download=align.download
GIB=1024**3


def remaining():
    return shutil.disk_usage(W).free/GIB


def guard(extra):
    free=remaining()
    if free<49+extra:
        raise RuntimeError(f'Current margin {free:.2f} GiB, inspect staging before allocating {extra:.2f} GiB')
    return free


def cached_download(row,folder):
    name=row.run_accession
    assert name in ACCESSIONS and folder==W/'scratch/fragments'/name
    record=RECORD/(name+'_conversion.json')
    archive=folder/(name+'.sra')
    fastqs=[folder/f'in{i}.fq.gz' for i in [1,2]]
    converter=align.R/'investigations/rna/quantify_public_rna.py'
    source=dict(accession=name,original_pairs=int(row.spots),metadata=hash_file(META),
                engine=hash_file(Path(align.__file__)),converter=hash_file(converter))
    if record.exists():
        meta=json.loads(record.read_text())
        assert source==meta['source'] and meta['route']=='normalized_sra'
        for f in fastqs:
            assert hash_file(f)==meta['files'][f.name]['sha256']
        align.log('verified stored normalized mates',name)
    else:
        # The compressed archive and a level-1 gzip copy of both mates.
        # Files are fetched only if missing or incomplete.
        arch=[s for x in sorted(align.RAW.glob('sra_part*.xml')) for el in align.ET.parse(x).iter('RUN')
              if el.attrib['accession']==name for s in el.iter('SRAFile') if s.get('semantic_name')=='SRA Normalized']
        assert len(arch)==1
        size=int(arch[0].get('size'))
        extra=(size-(archive.stat().st_size if archive.exists() else 0)+1.65*(row.size1+row.size2))/GIB
        align.log('space for archive and both mates',guard(extra),extra)
        f,route=original_download(row,folder)
        assert f==fastqs and route=='normalized_sra'
        meta=dict(source=source,route=route,archive_md5=arch[0].get('md5'),
              files={x.name:dict(bytes=x.stat().st_size,sha256=hash_file(x)) for x in fastqs})
        align.save(record,meta)
        align.log('verified conversion receipt',name,meta)
    if archive.exists():
        assert archive.resolve()==archive
        archive.unlink()
    extra=1.3*sum(f.stat().st_size for f in fastqs)/GIB
    align.log('space for trim',guard(extra),extra)
    return fastqs,meta['route']


def main():
    p=ArgumentParser()
    p.add_argument('run',choices=ACCESSIONS)
    p.add_argument('--threads',type=int,required=True)
    args=p.parse_args()
    assert 4<=args.threads<=8 and align.DATA==RECORD
    r=next(t for t in read(META).itertuples() if t.run_accession==args.run)
    assert str(r.url1)==str(r.url2)=='nan' and r.xml_title.startswith('H2AK119ub_late_')
    assert r.bases==202*r.spots and r.tissue=='cerebellum' and r.library_layout=='PAIRED'
    assert align.TEMP==W/'scratch/fragments'
    align.log('lab index',align.INDEX,'align.py',hash_file(Path(align.__file__)),
              'sharing',hash_file(Path(share_trim.__file__)),'public metadata',hash_file(META))
    align.free=lambda:guard(1.0)  # explicit, stage-specific guards precede allocation
    align.download=cached_download
    if not (RECORD/(args.run+'_complete.json')).exists():
        folder=align.resolve(args.run)
        assert folder.resolve()==folder and folder.parent==align.TEMP
        prior=align.trim(r,folder,args.threads)
        assert prior['route']=='normalized_sra' and prior['total_pairs']==r.spots
        if not (share_trim.ARCHIVE/(args.run+'_complete.json')).exists():
            share_trim.prepare(args.run)
        align.log('post-trim GiB',remaining())
    align.collect(r,args.threads)


if __name__=='__main__':main()
