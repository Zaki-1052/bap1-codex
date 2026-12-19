# paper/render.py
"""Produce the two-page review and an editable Word copy from the same Markdown."""
from pathlib import Path
import hashlib
import re
from io import BytesIO
from zipfile import ZipFile

import docx
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, RGBColor
from matplotlib.font_manager import FontProperties, findfont
import pymupdf as pdf

HERE = Path(__file__).resolve().parent
STEM = HERE / "Hi-C-review"
ink, sub, teal, muted = "112F44", "1D3447", "00645E", "465968"
hues = {v: tuple(n/255 for n in bytes.fromhex(v)) for v in [ink,sub,teal,muted,"E5F2F0","D2DFE4","F6F9FA"]}
body = STEM.with_suffix(".md").read_text().split("\n",1)[1]
pages = body.split("<!-- page -->")
assert len(pages)==2
fonts = {}
for code, family, weight in [("Text","DejaVu Sans","normal"), ("Strong","DejaVu Sans","bold"),
                             ("Title","DejaVu Serif","bold")]:
    path = str(findfont(FontProperties(family=family, weight=weight), fallback_to_default=False))
    fonts[code] = path, pdf.Font(fontfile=path)


def parse(pg):
    for part in pg.strip().split("\n\n"):
        s = part.strip()
        if s.startswith("# "):
            yield "title",s[2:]
        elif s.startswith("## "):
            yield "heading",s[3:]
        elif s.startswith("|"):
            t=[[cell.strip() for cell in row.strip("|").split("|")] for row in s.splitlines()]
            assert set(t[1])=={"---"} and all(len(row)==len(t[0]) for row in t)
            yield "table",[t[0],*t[2:]]
        else:
            yield "text",s


def words(s):
    return s.replace("**","").replace("⟨","").replace(chr(96),"")


def widths(n):
    return {3:[131,160,233],4:[151,108,122,143]}[n]


def line(x,y,text,size=10,face="Text",color=sub,limit=569):
    file,f = fonts[face]
    assert all(f.has_glyph(ord(c)) for c in text),text
    assert x+f.text_length(text,fontsize=size)<=limit+.03,(text,x+f.text_length(text,fontsize=size),limit)
    page.insert_text((x,y),text,fontname=face,fontfile=file,fontsize=size,color=hues[color])


def wrap(s, space, size, face="Text"):
    r=[]
    text=""
    for word in s.split():
        test=(text+" "+word).strip()
        if fonts[face][1].text_length(test,fontsize=size)>space:
            r.append(text)
            test=word
        text=test
    r.append(text)
    return r


def grid(y, table):
    ws=widths(len(table[0]))
    for j,row in enumerate(table):
        face="Strong" if j==0 else "Text"
        data=[wrap(c,s-16,9.2,face) for c,s in zip(row,ws,strict=True)]
        h=11.9*max(map(len,data))+11
        if j%2==0:
            fill="E5F2F0" if j==0 else "F6F9FA"
            page.draw_rect((44,y,568,y+h),fill=hues[fill],width=0)
        x=44
        for column, width in zip(data,ws,strict=True):
            for i,t in enumerate(column):
                line(x+8,y+14+i*11.9,t,9.2,face,teal if j==0 else ink,limit=x+width-6)
            x+=width
        y+=h
        page.draw_line((44,y),(568,y),color=hues["D2DFE4"],width=.5)
    return y+19


def pdf_note():
    global page
    out=pdf.open()
    for n, pg in enumerate(pages):
        page=out.new_page(width=612,height=792)
        line(44,35,"FERGUSON LAB     /     HI-C     /     INTERNAL DISCUSSION",8.2,"Strong",teal)
        line(439,35,"19 DEC 2026      ·      "+str(n+1)+" / 2",8.2,"Strong",muted)
        page.draw_line((44,46),(568,46),color=hues[teal],width=1.4)
        y=80
        for j,(kind,raw) in enumerate(parse(pg)):
            if kind=="table":
                y=grid(y-5,raw)
            elif kind=="title":
                line(44,y,raw,19.8,"Title",ink)
                y+=23
            elif kind=="heading":
                y+=5
                line(44,y,raw,12,"Strong",teal)
                y+=18
            else:
                emphasis=(n==0 and j==1)
                size=10.5 if emphasis else 10.2
                face="Strong" if emphasis else "Text"
                lines=wrap(words(raw),524,size,face)
                for v in lines:
                    line(44,y,v,size,face,ink if emphasis else sub)
                    y+=14.0 if n==0 else 13.6
                y+=8
        print("Page",n+1,"last baseline",round(y-21.6,1))
        assert y-21.6<736
        page.draw_line((44,747),(568,747),color=hues["D2DFE4"],width=.8)
        line(44,766,"Ferguson Lab    /    Bap1, Math1-Cre cerebellum",8.3,"Text",muted)
        line(355,766,"Analysis and source files    /    paper/README.md",8.1,"Text",muted)
    out.set_toc([[1,list(parse(pg))[0][1],n+1] for n,pg in enumerate(pages)])
    out.set_metadata({"title": "Bap1 Hi-C results to check together","author":"Astra"})
    out.subset_fonts()
    content=out.tobytes(garbage=4,deflate=True)
    with pdf.open(stream=content,filetype="pdf") as chk:
        for n,v in enumerate(chk):
            assert all(x[0]>=40 and x[2]<=573 for x in v.get_text("words"))
            got=" ".join(v.get_text().split())
            for kind,t in parse(pages[n]):
                if kind=="table":
                    assert all(c in got for row in t for c in row)
                else:
                    assert words(t) in got,words(t)
    return content


def para(p, s, size, color=sub, bold=False, before=0, after=5, leading=12.5):
    fmt=p.paragraph_format
    fmt.space_before=Pt(before)
    fmt.space_after=Pt(after)
    fmt.line_spacing=Pt(leading)
    fmt.widow_control=False
    for i, value in enumerate(s.split("**")):
        if not value: continue
        r=p.add_run(words(value))
        r.bold=bold or i%2==1
        r.font.name="Arial"
        r.font.size=Pt(size)
        r.font.color.rgb=RGBColor.from_string(color)


def word_note():
    doc=docx.Document()
    doc.core_properties.title="Bap1 Hi-C results to check together"
    doc.core_properties.author="Astra"
    doc.core_properties.comments=""
    sec=doc.sections[0]
    sec.page_height, sec.page_width=Pt(792),Pt(612)
    sec.left_margin=sec.right_margin=Pt(44)
    sec.top_margin=Pt(55)
    sec.bottom_margin=Pt(47)
    sec.header_distance=sec.footer_distance=Pt(26)
    para(sec.header.paragraphs[0],"FERGUSON LAB     /     HI-C     /     INTERNAL DISCUSSION     /     19 DEC 2026",8.5,teal,True,after=0)
    para(sec.footer.paragraphs[0],"Bap1, Math1-Cre cerebellum      /      Analysis and source files in paper/README.md",8.2,muted,after=0)
    for n,pg in enumerate(pages):
        for i,(k,t) in enumerate(parse(pg)):
            if k=="table":
                table=doc.add_table(rows=0,cols=len(t[0]))
                table.autofit=False
                ws=widths(len(t[0]))
                for col,w in zip(table.columns,ws,strict=True):
                    col.width=Pt(w)
                for j,row in enumerate(t):
                    cells=table.add_row().cells
                    for cell,name,w in zip(cells,row,ws,strict=True):
                        cell.width=Pt(w)
                        para(cell.paragraphs[0],name,9.3,teal if not j else sub,not j,before=4,after=4,leading=11.6)
                        shade=OxmlElement("w:shd")
                        shade.set(qn("w:fill"),"E5F2F0" if j==0 else ("F2F6F7" if j%2==0 else "F9FAFB"))
                        cell._tc.get_or_add_tcPr().append(shade)
            elif k=="title":
                p=doc.add_paragraph()
                p.paragraph_format.page_break_before=bool(n)
                para(p,t,19.5,ink,True,after=9,leading=24)
            elif k=="heading":
                para(doc.add_paragraph(),t,12.1,teal,True,before=6,after=4,leading=15)
            else:
                para(doc.add_paragraph(),t,10.5,before=3,after=5,leading=13.4)
    b=BytesIO()
    doc.save(b)
    with ZipFile(b) as z:
        assert z.testzip() is None
        assert b"TargetMode=\"External\"" not in z.read("word/_rels/document.xml.rels")
    chk=docx.Document(b)
    texts=[p.text for p in chk.paragraphs]
    texts.extend(c.text for v in chk.tables for r in v.rows for c in r.cells)
    wanted=[]
    for pg in pages:
        for kind,t in parse(pg):
            if kind=="table":wanted.extend(c for row in t for c in row)
            else:wanted.append(words(t))
    assert sorted(texts)==sorted(wanted)
    print("Word readback",len(texts),"paragraphs and cells, all matched")
    return b.getvalue()


if __name__=="__main__":
    print("python-docx",docx.__version__,"pymupdf",pdf.__version__)
    for ext,b in [("pdf",pdf_note()),("docx",word_note())]:
        path=STEM.with_suffix("."+ext)
        path.write_bytes(b)
        print(path.name,len(b),hashlib.sha256(b).hexdigest())
