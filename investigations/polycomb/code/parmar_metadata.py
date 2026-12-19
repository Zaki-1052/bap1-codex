# investigations/polycomb/code/parmar_metadata.py
"""Verify public cerebellar reference H3K27me1 runs independently of SRA experiment titles."""
from helpers import *
from xml.etree import ElementTree as ET
from checkpoint_me3 import log, cmdline, save
import requests, re, subprocess, sys, argparse, shutil, hashlib, json

NORMAL=RET/'parmar'
WORKING=SCRATCH/'parmar'
WORKING.mkdir(exist_ok=True)
TOOLKIT=Path(os.environ.get('TE_ANALYSIS','/home/ubuntu/miniconda3/envs/te_analysis'))
ROW=TAB/'parmar_libraries.tsv'
CHUNK_SIZE=3000000

def metadata():
    en=read(NORMAL/'ena.tsv')
    assert len(en)==en.run_accession.nunique()==en.sample_accession.nunique()==62
    bios={x.get('accession'):x for x in ET.parse(NORMAL/'biosample.xml').iter('BioSample')}
    pkg={x.find('./RUN_SET/RUN').get('accession'):x for x in ET.parse(NORMAL/'sra.xml').iter('EXPERIMENT_PACKAGE')}
    assert set(bios)==set(en.sample_accession) and set(pkg)==set(en.run_accession)
    out=[]
    for r in en.itertuples(index=False):
        b=bios[r.sample_accession]
        s=pkg[r.run_accession]
        label=b.findtext('.//Id[@db_label="Sample name"]')
        if 'K27me1' not in label:continue
        assert label==s.find('SAMPLE').get('alias')
        assert s.findtext('./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace="BioSample"]')==r.sample_accession
        assert s.findtext('./SAMPLE/SAMPLE_NAME/TAXON_ID')=='10090' and b.get('access')=='public'
        assert s.find('.//LIBRARY_LAYOUT/PAIRED') is not None
        assert s.findtext('.//LIBRARY_SOURCE')=='GENOMIC'
        x=re.fullmatch(r'H3K27me1Cerebellum(Early|Late)([12])',label)
        assert x, label
        age='12d' if x[1]=='Early' else '94d'
        props={a.get('attribute_name'):a.text for a in b.iter('Attribute')}
        other={a.findtext('TAG'):a.findtext('VALUE') for a in s.iter('SAMPLE_ATTRIBUTE')}
        assert all(other[k]==v for k,v in props.items())
        run=s.find('./RUN_SET/RUN')
        assert run.get('alias')==props['modification']==label+'.bw'
        assert props['age']==age and props['tissue']=='cerebellum' and props['sex']=='male'
        assert props['strain']=='C57BL/6J'
        assert int(run.get('total_spots'))==r.read_count and int(run.get('total_bases'))==r.base_count==202*r.read_count
        filenames=sorted(t.get('filename') for t in run.iter('SRAFile') if t.get('supertype')=='Original')
        assert filenames==[label+f'R{i}.fastq.gz' for i in [1,2]]
        files=[t for t in run.iter('SRAFile') if t.get('semantic_name')=='SRA Normalized']
        assert len(files)==1
        f=files[0]
        loc=f.get('url')
        assert loc==f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{r.run_accession}/{r.run_accession}'
        assert f.get('cluster')=='public' and f.get('filename')==r.run_accession
        out.append(dict(accession=r.run_accession,biosample=r.sample_accession,label=label,
                         rep=int(x[2]),stage='P12' if x[1]=='Early' else 'P94',
                         sample=props['modification'],tissue=props['tissue'],sex=props['sex'],strain=props['strain'],
                         collection=props['collection_date'],experiment_title=s.findtext('./EXPERIMENT/TITLE'),
                         layout='paired',originals=','.join(filenames),reads=r.read_count,bases=r.base_count,
                         url=loc,md5=f.get('md5'),size=int(f.get('size'))))
    table=pd.DataFrame(out).sort_values(['rep','stage'],ascending=[True,False])
    assert len(table)==4 and table.groupby('stage').rep.nunique().eq(2).all() and table.md5.nunique()==4
    # Experimental comparator only. No shared BioSample, FASTQ, or collection day with the Bap1 H3K27me1 runs.
    lab=read(R/'investigations/fragments/results/public_metadata.tsv')
    lab=lab[lab.xml_title.str.startswith('H3K27me1_late')]
    assert len(lab)==8 and not set(table.collection)&set(lab.collection_date)
    assert not set(table.biosample)&set(lab.sample_accession)
    print(table.to_string(index=False),flush=True)
    write(table,ROW)
    for f in ['biosample.xml','sra.xml','ena.tsv','analysis.tsv']:print(f,hash_file(NORMAL/f),flush=True)

def vdb(name,args):
    return cmdline(['conda','run','--prefix',TOOLKIT,'--no-capture-output',name,*args])

def config(folder):
    env=os.environ.copy()
    env['HOME']=str(folder)
    env['TMPDIR']=str(folder)
    env['NCBI_SETTINGS']=str(folder/'user-settings.mkfg')
    return env

def resolve(r):
    folder=WORKING/r.accession
    folder.mkdir(exist_ok=True)
    return folder,folder/(r.accession+'.sra')

def fetch(r):
    folder,path=resolve(r)
    if shutil.disk_usage(folder).free<r.size+61*1024**3:raise RuntimeError('protect disk')
    if not path.exists() or path.stat().st_size!=r.size:
        for j in range(4):
            cmd=['curl','--fail','--location','--silent','--show-error','--retry','3','--connect-timeout','30',
                 '--max-time','1200','--continue-at','-','--output',path,r.url]
            code=subprocess.run(cmdline(cmd)).returncode
            if code==0:break
            log('archive retrieval failed',path,code)
            if code not in [18,28,56] or j==3:raise subprocess.CalledProcessError(code,cmd)
    with path.open('rb') as stream:
        md5=hashlib.file_digest(stream,'md5').hexdigest()
    log(path.name,path.stat().st_size,md5)
    assert path.stat().st_size==r.size and md5==r.md5
    proof=folder/'source.json'
    props=dict(accession=r.accession,size=r.size,md5=md5,mtime=path.stat().st_mtime_ns)
    if proof.exists() and json.loads(proof.read_text())==props:return
    check=vdb('vdb-validate',[path])
    subprocess.run(check,cwd=folder,env=config(folder),check=True)
    save(proof,props)
    for args in [('--rows','1-2','--format','fastq1'),('--rows','1-2','--format','tab','--columns','READ_LEN,READ_TYPE,READ_FILTER')]:
        cmd=vdb('vdb-dump',[path,'--disable-multithreading',*args])
        a=subprocess.run(cmd,cwd=folder,env=config(folder),check=True,stdout=subprocess.PIPE)
        text=a.stdout.decode()
        # Include record shapes, suppress read sequence and quality.
        if args[-1]=='fastq1':
            token=text.splitlines()
            assert len(token)==16
            print([(token[i].split(' ')[0],len(token[i+1]),len(token[i+3])) for i in range(0,len(token),4)],flush=True)
        else:print(text,flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('command',choices=['metadata','probe'])
    if a.parse_args().command=='metadata':metadata()
    else:fetch(next(read(ROW).itertuples(index=False)))
