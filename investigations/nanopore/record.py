# investigations/nanopore/record.py
"""Inventory code, process logs, versions and reusable products for handoff to the primary investigator."""
from pathlib import Path
from datetime import datetime,timezone
import importlib.metadata as im
import sys
import platform
import subprocess
import tarfile
import re
import os
from data import pd,read,write,PROJ,DL,KEEP,TMP,R,W,TAB,hash_file

ROOT=PROJ/'provenance'
EARLY=ROOT/'initial'
COMMON=['code/activate.sh','code/core/common.py','investigations/assay_model/pilot.py',
        'investigations/acquisition/tiles.py','investigations/acquisition/trajectory.py',
        'investigations/sequence/grid.py','investigations/sequence/populations.py','investigations/sequence/preferences.py',
        'investigations/sequence/slopes.py','investigations/sequence/sources.py']
VERSIONS={'archive_initial':'archive.py','verify_base':'verify.py','repeat_verify':'verify.py','bed':'bed.py','check_map_initial':'check_map.R','figures_first':'figures.py',
          'match_orientation':'match_orientation.py','nested_initial':'nested.py','odds_collect':'odds.py',
          'odds_validation_initial':'odds_validation.py','pilot_external':'pilot_external.py','quality_collect':'quality.py',
          'quality':'quality_first_report.py','regions':'regions.py','validate_unreduced':'phenotype.py',
          'core_summary':'summarize.py','laboratory_summary':'summarize.py','support_summary':'summarize.py',
          'specificity_initial':'summarize.py','core_moments':'moments.py','laboratory_moments':'moments.py','support_moments':'moments.py'}


def metadata():
    packages=['numpy','scipy','pandas','statsmodels','pysam','openpyxl','matplotlib','pyarrow','requests','certifi']
    rows=[dict(software='python',version=sys.version.strip()),dict(software='platform',version=platform.platform())]
    rows.extend(dict(software=p,version=im.version(p)) for p in packages)
    for tool in ['gzip','grep','g++','curl','/usr/bin/time']:
        z=subprocess.run([tool,'--version'],check=True,capture_output=True,text=True)
        rows.append(dict(software=tool,version=(z.stdout+z.stderr).splitlines()[0]))
    rows.extend(dict(software=k,version=os.environ[k]) for k in
                ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','POLARS_MAX_THREADS'])
    write(pd.DataFrame(rows),ROOT/'software.tsv')
    paths=sorted([f for f in PROJ.iterdir() if f.suffix in ['.sh','.py','.cpp','.R']]+
                 [f for f in EARLY.iterdir() if f.is_file()]+[R/item for item in COMMON])
    manifest=[]
    with tarfile.open(ROOT/'code.tar.gz','w:gz') as out:
        for f in paths:
            name=f.relative_to(R).as_posix()
            if f.suffix=='.py':compile(f.read_text(),name,'exec')
            if f.suffix=='.sh':subprocess.run(['bash','-n',str(f)],check=True)
            manifest.append(dict(path=name,bytes=f.stat().st_size,sha256=hash_file(f)))
            out.add(f,arcname=name)
    write(pd.DataFrame(manifest),ROOT/'code.tsv')
    with tarfile.open(ROOT/'code.tar.gz','r:gz') as archive:
        for row in manifest:
            assert archive.extractfile(row['path']).read()==(R/row['path']).read_bytes()
    logs=[]
    for file in sorted((PROJ/'logs').glob('*.log')):
        if file.stem.startswith('record'):continue
        body=file.read_text()
        command=re.search(r'^Command: (.+)$',body,re.M)
        if not command:continue
        command=command.group(1).strip()
        name=command.split()[1]
        code=EARLY/VERSIONS[file.stem] if file.stem in VERSIONS else PROJ/name
        if file.stem=='pilot_initial':code=EARLY/'pilot_external.py'
        assert code.is_file(),code
        status=re.search(r'Exit status: (\d+)',body)
        rss=re.search(r'Maximum resident set size \(kbytes\): (\d+)',body)
        assert status and rss,file
        logs.append(dict(log=file.name,started=body.splitlines()[0],command=command,
                    source=code.relative_to(PROJ).as_posix(),status=int(status.group(1)),
                    max_kib=int(rss.group(1)),sha256=hash_file(file)))
    write(pd.DataFrame(logs),ROOT/'runs.tsv')
    print('code files',len(paths),'program logs',len(logs),'archive',hash_file(ROOT/'code.tar.gz'),flush=True)


def purpose(file,folder):
    name=file.relative_to(folder).parts[0]
    if folder==DL:
        if name.startswith('GSM'):return 'fetch.py'
        if name.startswith('GSE116') or name=='GSE116016.soft':return 'fetch_ace.py'
        if name.startswith('MOESM') and name.endswith('.txt'):return 'reproduce.sh sources (pdftotext)'
        if name.startswith(('MOESM','locality','supplement_')):return 'archive.py'
        if name.startswith(('publication','modkit')):return 'methods_sources.py'
        return 'fetch.py'
    if folder==KEEP:
        if name.startswith('GSM'):return 'bed.py all'
        return {'map':'coordinates.py','ace':'ace_counts.py all','rank':'rank_check.py all',
                'moments':'moments.py '+file.relative_to(folder).parts[1]}[name]
    if name.startswith(('matplotlib','cache')):return 'automatic cache'
    if name=='reference' or name.endswith('.chain'):return 'coordinates.py'
    return {'panel':'regions.py','outer.npz':'extended_words.py','age_sites.npz':'tails.py','decode':'build.sh'}[name]


def inventory():
    rows=[]
    known={}
    for table in ['downloads','source_files','ace_sources','archive_sources']:
        for row in read(TAB/f'{table}.tsv').itertuples():known[DL/row.name]=row.sha256
    for directory in [DL,KEEP,TMP]:
        total=0
        for f in sorted(directory.rglob('*')):
            if not f.is_file():continue
            source=purpose(f,directory)
            if source=='automatic cache':continue
            total+=f.stat().st_size
            fingerprint=known.get(f)
            if fingerprint is None:fingerprint=hash_file(f)
            rows.append(dict(path=f.relative_to(W).as_posix(),bytes=f.stat().st_size,sha256=fingerprint,
                             generated_by=source))
        print(directory,total,flush=True)
    write(pd.DataFrame(rows),ROOT/'work.tsv')
    print('total bytes in external inventory',sum(x['bytes'] for x in rows),flush=True)


def check_report():
    miss=[]
    for p in PROJ.glob('*.md'):
        for ref in re.findall(r'\]\(([^)]+)\)',p.read_text()):
            if ref.startswith(('http://','https://','#')):continue
            dest=(p.parent/ref.split('#')[0]).resolve()
            if not dest.exists() and dest!=(ROOT/'outputs.tsv').resolve():miss.append((p.name,ref))
    assert not miss,miss
    files=[f for folder in [TAB,PROJ/'figures'] for f in folder.glob('*') if f.is_file()]
    files.extend(PROJ.glob('*.md'))
    records=[]
    for f in sorted(files):
        assert f.stat().st_size>0
        records.append(dict(path=f.relative_to(PROJ).as_posix(),bytes=f.stat().st_size,sha256=hash_file(f)))
    write(pd.DataFrame(records),ROOT/'outputs.tsv')
    print('review files',len(records),'all local review links present')
    print('UTC',datetime.now(timezone.utc).isoformat())


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=['all','inventory','links'])
    stage=parser.parse_args().stage
    if stage=='all':metadata()
    if stage in ['all','inventory']:inventory()
    if stage in ['all','links']:check_report()
