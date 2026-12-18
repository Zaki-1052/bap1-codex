# investigations/ring_dna/fetch.py
"""Download the exact published P21 neuron methylomes, DNMT tracks and reference sequences."""
from references import *
import gzip,subprocess,shutil,json
from argparse import ArgumentParser
from urllib.parse import urlparse

BASE9='https://hgdownload.soe.ucsc.edu/goldenPath/mm9/bigZips/'
GU_IDS=[*range(5683981,5683989),5683973,5683974,5005395,5005396,5683978,5683977,5683976,5683975]
LI_IDS=[4209246,4209247,4209248,4209249]
SITE=DOWN/'geo'
SITE.mkdir(exist_ok=True)


def samples(series,wanted):
    x=(DOWN/(series+'.soft')).read_text()
    expected=read(TAB/'external_files.tsv').set_index('file')
    assert hash_file(DOWN/(series+'.soft'))==expected.loc[series+'.soft','sha256']
    out=[]
    for number in wanted:
        gsm='GSM'+str(number)
        body=x.split('^SAMPLE = '+gsm+'\n')[1].split('\n^')[0]
        def field(key):
            v=re.findall('!Sample_'+key+' = (.+)',body)
            assert len(v)==1
            return v[0]
        link=field('supplementary_file_1').replace('ftp:','https:')
        name=link.split('/')[-1]
        assert name.startswith(gsm) and urlparse(link).hostname=='ftp.ncbi.nlm.nih.gov'
        desc=re.findall('!Sample_characteristics_ch1 = (.+)',body)
        build=re.findall('!Sample_data_processing = Genome_build: (.+)',body)
        assert build==(['mm9'] if series=='GSE164265' else ['mm10']),build
        out.append(dict(gsm=gsm,series=series,file=name,title=field('title'),sample=' | '.join(desc),assembly=build[0],url=link,md5_expected=''))
    return out


def select(study):
    if study=='gu':return samples('GSE164265',GU_IDS)
    if study=='li':return samples('GSE141587',LI_IDS)
    if study=='mm9':
        sums=get(BASE9+'md5sum.txt').decode()
        row=[s.split() for s in sums.splitlines() if s.split()[-1]=='chromFa.tar.gz']
        assert len(row)==1
        return [dict(gsm='mm9',series='UCSC',file='mm9.chromFa.tar.gz',title='mm9',sample='genome',assembly='mm9',
                     url=BASE9+row[0][1],md5_expected=row[0][0])]
    raise ValueError(study)


def size_of(r):
    s=requests.head(r['url'],timeout=(20,60))
    s.raise_for_status()
    return {**r,'size':int(s.headers['Content-Length']),'modified':s.headers['Last-Modified']}


def retrieve(row):
    f=SITE/row['file']
    check=SITE/(row['gsm']+'.json')
    if f.exists() and check.exists():
        info=json.loads(check.read_text())
        assert all(info[k]==v for k,v in row.items()) and hash_file(f)==info['sha256']
        print('verified prior',f.name,flush=True)
        return info
    t=f.with_suffix(f.suffix+'.partial')
    if not t.exists() or t.stat().st_size!=row['size']:
        cmd=['curl','-fsSL','--retry','5','--retry-connrefused','--connect-timeout','30','--max-time','3600',
             '--continue-at','-','--output',str(t),row['url']]
        print('running',cmd,flush=True)
        subprocess.run(cmd,check=True)
    assert t.stat().st_size==row['size']
    if row['md5_expected']:
        with t.open('rb') as h:assert hashlib.file_digest(h,'md5').hexdigest()==row['md5_expected']
    if f.name.endswith('.gz'):subprocess.run(['gzip','-t',str(t)],check=True)
    info={**row,'sha256':hash_file(t)}
    t.replace(f)
    tmp=check.with_suffix('.partial')
    tmp.write_text(json.dumps(info,indent=2)+'\n');tmp.replace(check)
    print('completed',f.name,row['size'],info['sha256'],flush=True)
    return info


def main():
    ap=ArgumentParser()
    ap.add_argument('study',choices=['mm9','gu','li'])
    ap.add_argument('--workers',type=int,default=2)
    ap.add_argument('--list',action='store_true')
    args=ap.parse_args()
    source=select(args.study)
    with ThreadPoolExecutor(args.workers) as jobs:
        rows=list(jobs.map(size_of,source))
        write(pd.DataFrame(rows),TAB/f'{args.study}_sources.tsv')
        size=sum(q['size'] for q in rows)
        print('bytes',size,flush=True)
        if not args.list:
            assert shutil.disk_usage(W).free-size>62*1024**3
            checks=list(jobs.map(retrieve,rows))
            write(pd.DataFrame(checks),TAB/f'{args.study}_checks.tsv')


if __name__=='__main__':main()
