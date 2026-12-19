# investigations/inside_genes/nsd_series.py
"""Find processed methylation and targeting data deposited at series level."""
from nsd_inventory import *
import time

if __name__=='__main__':
    series=re.findall(r'!Series_relation = SuperSeries of: (GSE\d+)',(DOWN/'GSE212847.soft').read_text())
    assert len(series)==6
    info=[];sources=[]
    for name in series:
        f=DOWN/(name+'.meta')
        url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+name+'&targ=self&form=text&view=full'
        if not f.exists():
            v=requests.get(url,timeout=(15,45))
            v.raise_for_status()
            assert ('^SERIES = '+name) in v.text
            f.write_bytes(v.content)
            time.sleep(.5)
        text=f.read_text()
        title,=re.findall('!Series_title = (.+)',text)
        files=re.findall('!Series_supplementary_file = (.+)',text)
        print(name,title,len(files),flush=True)
        sources.append(dict(series=name,url=url,file=f.name,sha256=hash_file(f)))
        for link in files:
            print(' ',link,flush=True)
            link=link.replace('ftp:','https:')
            info.append(dict(series=name,title=title,url=link,file=link.split('/')[-1]))
    write(pd.DataFrame(sources),TAB/'nsd_subseries.tsv')
    write(pd.DataFrame(info),TAB/'nsd_supplements.tsv')
