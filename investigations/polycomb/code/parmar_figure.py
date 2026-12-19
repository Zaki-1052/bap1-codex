# investigations/polycomb/code/parmar_figure.py
"""Read the comparator's submitted reagent list and inspect labeled and unlabeled gene summaries."""
from helpers import *
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import openpyxl
import importlib.metadata as versions

STUDY=RET/'parmar'
def summary():
    print('openpyxl',versions.version('openpyxl'))
    paths=[STUDY/f'pgen.1011843.s00{i}.{ext}' for i,ext in enumerate(['docx','xlsx','xlsx','tif'],1)]
    files=pd.DataFrame([dict(path=f,url='https://pmc-oa-opendata.s3.amazonaws.com/PMC12500107.1/'+f.name,
                        sha256=hash_file(f),size=f.stat().st_size) for f in paths])
    write(files,TAB/'parmar_supplements.tsv')
    with ZipFile(paths[0]) as z:
        xml=ET.fromstring(z.read('word/document.xml'))
    rows=[]
    for row in xml.findall('.//{*}tr'):
        a=[''.join(x.itertext()).strip() for x in row.findall('./{*}tc')]
        if a and a[0] in ['H3K27me1','H3K27me3','H3K27ac','H3K4me3']:rows.append(a)
    print(rows,flush=True)
    assert len(rows)==4
    write(pd.DataFrame(rows,columns=['target','supplier','identifier']),TAB/'parmar_reagents.tsv')
    regions=pd.read_excel(paths[1],header=None,names=COLUMNS)
    assert regions.start.lt(regions.end).all()
    print('normal study supplementary mask',len(regions),regions.duplicated().sum())
    ref=bed(L/'workdir/Func_annotation_v2/250123blacklist.bed')
    n=len(regions.drop_duplicates().merge(ref.drop_duplicates(),on=COLUMNS,validate='1:1'))
    print('matching unique mask coordinates',n,'of',len(regions.drop_duplicates()),'supplement and',len(ref.drop_duplicates()),'lab',flush=True)
    write(regions,TAB/'parmar_mask.tsv')
    book=openpyxl.load_workbook(paths[2],read_only=True,data_only=True)
    print('sheets',book.sheetnames,flush=True)
    for sheet in ['8C','9C','S13A']:
        tab=pd.DataFrame(book[sheet].values)
        print(sheet,tab.shape,tab.head(4).to_string(),tab.tail(3).to_string(),flush=True)
        if sheet=='8C':
            assert list(tab.iloc[0])==[None,'H3K27me1_ctrl1','H3K27me1_ctrl2','RNAseq_1','RNAseq_2']
            named=tab.iloc[1:].set_axis(['name','me1_1','me1_2','rna1','rna2'],axis=1).reset_index(drop=True)
            for k in named.columns[1:]:named[k]=pd.to_numeric(named[k])
        if sheet=='9C':
            assert [k.strip() for k in tab.iloc[0]]==['early','late']
            paired=tab.iloc[1:].set_axis(['early','late'],axis=1).reset_index(drop=True).apply(pd.to_numeric)
    print('8C genes',len(named),'unique',named.name.nunique(),'nulls',named.isna().sum().to_dict())
    print('9C',len(paired),'nulls',paired.isna().sum().to_dict(),flush=True)
    # An exact value match is not a gene identifier. Check only summary overlap, never join by values.
    for k,v in [('me1_1',named.me1_1),('me1_2',named.me1_2),('mean',named[['me1_1','me1_2']].mean(axis=1))]:
        for mark,other in paired.items():
            print('equal values',k,mark,v.isin(other).sum(),flush=True)
    for tag,z in [('8C',named),('9C',paired)]:write(z,TAB/f'parmar_{tag}.tsv.gz')
    print('labeled rows',named[named.name.isin(['Mctp1','Rims1','Zbtb20','Lsamp','Syt1','Drosha'])].to_string(index=False))
if __name__=='__main__':summary()
