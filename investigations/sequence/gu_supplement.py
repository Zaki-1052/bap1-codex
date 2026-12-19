# investigations/sequence/gu_supplement.py
"""The NIH manuscript archive lacks the workbook. Read the linked publisher tables."""
from gu_tissue import *

if __name__=='__main__':
    article='https://www.nature.com/articles/s41588-022-01063-6'
    name='41588_2022_1063_MOESM3_ESM.xlsx'
    url='https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01063-6/MediaObjects/'+name
    dest=DOWN/name
    if not dest.exists():
        html=fetch.get(article).decode()
        assert 'data-track-label="supplementary tables" href="'+url in html
        file=fetch.get(url)
        openpyxl.load_workbook(io.BytesIO(file),read_only=True)
        dest.write_bytes(file)
    b=openpyxl.load_workbook(dest,read_only=True,data_only=True)
    print([(k.title,k.max_row,k.max_column) for k in b],flush=True)
    write(pd.DataFrame([dict(article=article,url=url,file=name,sha256=hash_file(dest))]),TAB/'gu_control_file.tsv')
