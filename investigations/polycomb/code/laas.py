# investigations/polycomb/code/laas.py
"""Acquire P7 and P21 granule-cell ChIP and input tracks archived with Laas et al."""
from matlik_tiles import *

SOURCE=RET/'specificity/GSE329815_gsm.txt'
def reference():
    rows=[]
    for entry in SOURCE.read_text().split('^SAMPLE = ')[1:]:
        lines=entry.splitlines()
        if '!Sample_series_id = GSE330241' not in lines:continue
        gsm=lines[0]
        title=next(q.split(' = ',1)[1] for q in lines if q.startswith('!Sample_title = '))
        if not re.match('^(GC|GCP), P(7|21), (input for )?H3K',title):continue
        kind,age,name=title.split(', ')
        mark=name.removeprefix('input for ')
        role='input' if name.startswith('input') else 'IP'
        assert mark in ['H3K36me3','H3K36me2','H3K9me3','H3K27ac']
        assert (age=='P7')==(kind=='GCP')
        antibody=next(k.split('antibody: ',1)[1] for k in lines if k.startswith('!Sample_characteristics_ch1 = antibody:'))
        assert (role=='input')==(antibody=='input')
        if role=='IP':assert antibody.startswith(mark+' (')
        assert 'Assembly: mm10' in entry and 'Cerebellum' in entry and 'C57Bl/6J' in entry
        urls=[q.split(' = ',1)[1] for q in lines if q.startswith('!Sample_supplementary_file') and q.endswith('.bw')]
        assert len(urls)==1
        url=urls[0].replace('ftp://','https://')
        assert url.endswith(f'{gsm}_{age}_{kind}_{mark}_{role}.bw')
        rows.append(dict(gsm=gsm,title=title,age=age,role=role,mark=mark,cell=kind,antibody=antibody,url=url,reps='single_GSM'))
    x=pd.DataFrame(rows)
    assert len(x)==16 and x.gsm.is_unique and not x.duplicated(['age','role','mark']).any()
    return x.sort_values(['mark','age','role'],ascending=[False,True,True]).reset_index(drop=True)

if __name__=='__main__':
    x=reference()
    print(x[['gsm','age','role','antibody']].to_string(index=False))
    write(x,TAB/'laas_manifest.tsv')
    print('pyBigWig',pyBigWig.__version__)
    rows=[]
    for mark in ['H3K36me3','H3K36me2','H3K9me3','H3K27ac']:
        for r in x[x.mark.eq(mark)].itertuples(index=False):
            q=tile(r)
            assert q['title']==r.title
            rows.append({**q,'mark':mark,'antibody':r.antibody})
    out=pd.DataFrame(rows)
    assert len(out)==16
    write(out,TAB/'laas_tracks.tsv')
