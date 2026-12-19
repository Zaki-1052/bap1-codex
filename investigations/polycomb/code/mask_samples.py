# investigations/polycomb/code/mask_samples.py
"""Prepare one identical, stratified read subset per laboratory H3K27me3 sample for both alignments."""
import hashlib
import json
import shutil
import subprocess
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd

from helpers import R, RET, SCRATCH, TAB, W, hash_file, read, write
from parmar_metadata import config, vdb
from checkpoint_me3 import BIN, cmdline, log, save
from conway_reads import ranges, STRATA, READS, SEED

ARCHIVES = W/'downloads/bap1'
PANEL = TAB/'mask_h3k27_libraries.tsv'
CACHE = SCRATCH/'mask_pairs'
STORE = RET/'mask_pairs'
for subdir in [CACHE, STORE]:
    subdir.mkdir(exist_ok=True)


def prepare():
    published = R/'investigations/fragments/results/public_metadata.tsv'
    files = [published, TAB/'public_me3.tsv', TAB/'raw_early_samples.tsv', *sorted(ARCHIVES.glob('sra_part*.xml'))]
    headers = read(published)
    selected = headers[headers.xml_title.str.startswith('H3K27me3_')].copy()
    assert len(selected) == selected.run_accession.nunique() == 16
    assert selected.library_layout.eq('PAIRED').all() and selected.tissue.eq('cerebellum').all()
    assert selected.study_accession.eq('PRJNA1418631').all()
    assert selected.comment.str.contains('CUT&RUN',regex=False).all()
    assert (selected.spots * 202 == selected.bases).all()
    early = read(TAB/'raw_early_samples.tsv').set_index('run_accession')
    adult = read(TAB/'public_me3.tsv').set_index('accession')
    assert set(early.index)|set(adult.index) == set(selected.run_accession)
    archive = {}
    for path in files[3:]:
        for sample in ET.parse(path).iter('EXPERIMENT_PACKAGE'):
            runs = sample.findall('RUN_SET/RUN')
            assert len(runs) == 1
            key = runs[0].get('accession')
            assert key not in archive
            archive[key] = (sample, runs[0], path.name)
    output = []
    for r in selected.itertuples(index=False):
        sample, run, file = archive[r.run_accession]
        assert sample.findtext('EXPERIMENT/TITLE') == r.xml_title
        assert sample.find('EXPERIMENT/DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_LAYOUT/PAIRED') is not None
        assert r.sample_accession == sample.findtext('./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace="BioSample"]')
        assert r.spots == int(run.get('total_spots')) and r.bases == int(run.get('total_bases'))
        stage = 'P12' if r.run_accession in early.index else 'adult'
        other = (early if stage == 'P12' else adult).loc[r.run_accession]
        assert other.label == r.public_name and r.age == other.age and r.sex == other.sex
        assert other.condition == ('ctrl' if r.xml_title.endswith('_control') else 'mut')
        assert r.collection_date == other.collection_date and int(r.public_name[-1]) == other.rep
        original = sorted([s for s in run.iter('SRAFile') if s.get('supertype') == 'Original'],
                          key=lambda a:a.get('filename'))
        assert len(original) == 2
        for i, item in enumerate(original,1):
            assert item.get('filename') == getattr(r, 'filename'+str(i)) == f'{r.public_name}R{i}.fastq.gz'
            assert item.get('md5') == getattr(r, 'md5'+str(i))
        source, = [s for s in run.iter('SRAFile') if s.get('semantic_name') == 'SRA Normalized']
        expected = f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{r.run_accession}/{r.run_accession}'
        assert source.get('cluster') == 'public' and source.get('url') == expected
        output.append(dict(run_accession=r.run_accession,biosample=r.sample_accession,label=r.public_name,
           condition=other.condition,stage=stage,rep=other.rep,collection=r.collection_date,
           sex=r.sex,age=r.age,read_count=r.spots,base_count=r.bases,archive=expected,md5=source.get('md5'),
           size=int(source.get('size')),source_xml=file,original1=r.md51,original2=r.md52))
    roster = pd.DataFrame(output).sort_values(['stage','rep','condition'],ascending=[False,True,True]).reset_index(drop=True)
    assert roster.groupby(['stage','rep']).condition.nunique().eq(2).all()
    assert roster.groupby(['stage','rep']).sex.nunique().eq(1).all()
    assert roster.groupby(['stage','rep']).collection.nunique().eq(1).all()
    assert roster.md5.nunique()==16 and roster.read_count.min()>=READS
    print(roster[['run_accession','label','stage','condition','rep','sex','age','read_count','size']].to_string(index=False))
    spec = [dict(path=f,sha256=hash_file(f)) for f in files]
    write(roster,PANEL)
    write(pd.DataFrame(spec),TAB/'mask_h3k27_sources.tsv')


def validate_archive(r, folder):
    archive = folder/(r.run_accession+'.sra')
    proof = folder/'source.json'
    if proof.exists():
        old = json.loads(proof.read_text())
        assert old == dict(md5=r.md5,size=r.size,stamp=archive.stat().st_mtime_ns)
        return archive
    if shutil.disk_usage(folder).free < r.size + 58*1024**3:
        raise RuntimeError('protect free workspace')
    if not archive.exists() or archive.stat().st_size < r.size:
        subprocess.run(cmdline(['curl','--fail','--silent','--show-error','--location','--continue-at','-',
                '--retry','4','--connect-timeout','30','--max-time','900','--output',archive,r.archive]),check=True)
    assert archive.stat().st_size == r.size
    with archive.open('rb') as h:
        md5 = hashlib.file_digest(h, 'md5').hexdigest()
    log(r.run_accession,'normalized SRA bytes and MD5',r.size,md5)
    if md5 != r.md5:
        raise ValueError((r.run_accession,md5,r.md5))
    subprocess.run(vdb('vdb-validate',[archive]),cwd=folder,env=config(folder),check=True)
    save(proof,dict(md5=r.md5,size=r.size,stamp=archive.stat().st_mtime_ns))
    return archive


def extract(r, folder):
    archive = validate_archive(r, folder)
    chunks = ranges(r)
    thresholds = ','.join(f'{i}-{j}' for _,i,j in chunks)
    q = vdb('vdb-dump',[archive,'--disable-multithreading','--rows',thresholds,'--format','fastq1'])
    raw = [folder/f'untrimmed{i}.fq' for i in (1,2)]
    n = 0
    prefix = ('@'+archive.name+'.').encode()
    with subprocess.Popen(q,cwd=folder,env=config(folder),stdout=subprocess.PIPE,bufsize=2**20) as proc:
        data=proc.stdout
        with raw[0].open('wb') as one, raw[1].open('wb') as two:
            for _,first,last in chunks:
                for spot in range(first,last+1):
                    tag = str(spot).encode()
                    for digit, file in [(b'1',one),(b'2',two)]:
                        head,seq,sep,qual=[data.readline() for _ in range(4)]
                        assert head.split(b' ',1)[0]==prefix+tag+b'.'+digit and sep.startswith(b'+')
                        assert len(seq)==len(qual)==102 and seq.endswith(b'\n') and qual.endswith(b'\n')
                        file.write(b'@'+tag+b'/'+digit+b'\n'+seq+b'+\n'+qual)
                    n+=1
            assert not data.readline()
        status=proc.wait()
    assert n==READS and status==0
    log('extracted complete pairs',n,r.run_accession)
    return raw, archive


def trim(r, folder):
    if shutil.disk_usage(folder).free < 58*1024**3:
        raise RuntimeError('protect scratch during paired selection')
    raw, archive = extract(r, folder)
    mates = [folder/f'trimmed{i}.fq' for i in (1,2)]
    info = folder/'fastp.json'
    report = folder/'fastp.html'
    cmd = [BIN/'fastp','-i',raw[0],'-I',raw[1],'-o',mates[0],'-O',mates[1],
           '--thread','1','--length_required','20','--detect_adapter_for_pe','--trim_poly_g',
           '--json',info,'--html',report]
    subprocess.run(cmdline(cmd),check=True,cwd=folder,env=config(folder))
    qc = json.loads(info.read_text())
    before = qc['summary']['before_filtering']
    after = qc['summary']['after_filtering']
    assert before['total_reads']==2*READS and before['total_bases']==202*READS
    assert 0 < after['total_reads'] <= before['total_reads'] and after['total_reads']%2==0
    report_data=dict(run=r.run_accession,source_md5=r.md5,seed=SEED,strata=STRATA,ranges=ranges(r),
                numpy=np.__version__,n=READS,selected=[hash_file(f) for f in raw],
                after_pairs=after['total_reads']//2,trimmed=[hash_file(f) for f in mates],
                summary=qc['summary'],filtering=qc['filtering_result'],duplication=qc['duplication'])
    save(STORE/(r.run_accession+'_trim.json'),report_data)
    log(r.run_accession,'posttrim',report_data['after_pairs'],'checksums',report_data['trimmed'])
    for f in [*raw,archive,info,report]:
        f.unlink()


if __name__ == '__main__':
    prepare()
