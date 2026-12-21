# discussion/astra-lab-meeting/build/check.py
from pathlib import Path
from zipfile import ZipFile
from lxml import etree as et
from pypdf import PdfReader
from subprocess import check_output
import json,re,sys,hashlib
b=Path(__file__).resolve().parent
d=b.parent
base=d.parents[1]
draft=b/sys.argv[1]
slides=json.loads((draft/'inventory.json').read_text())
index=(d/'sources.md').read_text()
pdf=PdfReader(d/'BAP1.pdf')
links=re.findall(r'\]\(([^)]+)\)',index)
for link in links:
    assert (d/link).is_file(),link
print('Checked relative links',len(links))
assert len(pdf.pages)==len(slides)==30
ns={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
with ZipFile(d/'BAP1.pptx') as z:
    assert z.testzip() is None
    for i,item in enumerate(slides,1):
        slide=et.fromstring(z.read(f'ppt/slides/slide{i}.xml'))
        notes=et.fromstring(z.read(f'ppt/notesSlides/notesSlide{i}.xml'))
        strings=notes.xpath('//a:t/text()',namespaces=ns)
        content='\n'.join(strings)
        for t in item['n']: assert t in content,(i,t)
        paths=content.split('Repository sources\n')[1].strip().splitlines()
        for path in paths:
            assert (base/path).is_file() and '../../'+path in index,(i,path)
        cells=slide.findall('.//a:tbl',ns)
        imgs=slide.findall('.//p:pic',ns)
        assert len(cells)==int('data' in item)
        if cells:
            actual=[[''.join(c.itertext()) for c in row.findall('a:tc',ns)] for row in cells[0].findall('a:tr',ns)]
            assert actual==item['data'],(i,actual)
        assert bool(imgs)==('pic' in item)
        normalize=lambda v:re.sub(r'\s+','',v)
        printed=normalize(check_output(['pdftotext','-layout','-f',str(i),'-l',str(i),d/'BAP1.pdf','-'],text=True))
        for t in [item['title'],item.get('take',''),item.get('sub','')]:
            assert normalize(t) in printed,(i,t)
        print(i,'notes',len(item['n']),'sources',len(paths),'tables',len(cells),'panels',len(imgs))
for f in ('BAP1.pptx','BAP1.pdf','sources.md'):
    print(f,hashlib.sha256((d/f).read_bytes()).hexdigest())

