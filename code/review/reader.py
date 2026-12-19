# code/review/reader.py
"""Build a local reader from the report, audit and supporting Markdown. No remote assets or services."""
from collections import Counter
import hashlib
import html
from pathlib import Path
from urllib.parse import urlsplit,unquote,quote
import re
import struct
import sys
import markdown_it
from markdown_it import MarkdownIt

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/"Review.html"
HERE=Path(__file__).resolve().parent
M=MarkdownIt("commonmark",{"html":False}).enable("table")
TOP={"README.md":"Overview","FINDINGS.md":"Scientific report","reviews/final/README.md":"Corrections",
     "paper/README.md":"Hi-C paper review",
     "verification/README.md":"Check the DNA results","REPRODUCE.md":"Reproduction guide",
     "manifests/grant_scope.md":"Assay availability","literature/README.md":"Literature",
     "memory/hypotheses.md":"Hypothesis register"}
SKIP={"checkpoint","handoff","next","live","current","resume","ACTIVE_ASSIGNMENT","FINISH",
      "index_updates","index_proposal","proposed_hypothesis_updates","proposals","response"}
ESC=html.escape


def included():
    todo=list(TOP)
    for g in ["investigations/*/*.md","investigations/noncg/records/literature.md","reviews/*/*.md",
              "reviews/final/*/*.md","reviews/audit_contacts/loops/*.md","literature/*.md","code/core/README.md",
              "paper/reproduce.md","memory/fullpeaks.md","memory/handoffs/reviewers.md","memory/handoffs/next_session.md"]:
        for f in sorted(ROOT.glob(g)):
            path=f.relative_to(ROOT).as_posix()
            if path in TOP or f.stem in SKIP or f.stem.endswith("_plan") or f.stem in ["plan","predictions"]:
                continue
            todo.append(path)
    assert len(todo)==len(set(todo))
    return todo


def slug(text):
    return re.sub(r"[^\w\- ]","",text.strip().lower()).replace(" ","-")


def heading_text(t):
    return "".join(a.content for a in t.children if a.type in ["text","code_inline"])


def parse(relative):
    node=ROOT/relative
    assert node.is_file() and not node.is_symlink()
    text=re.sub(r"^<!--[^>]+-->\s*","",node.read_text())
    tokens=M.parse(text)
    headings={}
    used=Counter()
    title=""
    for i,t in enumerate(tokens):
        if t.type!="heading_open":continue
        s=heading_text(tokens[i+1])
        if not title and t.tag=="h1":title=s
        frag=slug(s)
        idx=used[frag]
        used[frag]+=1
        if idx:frag+="-"+str(idx)
        assert frag not in headings
        headings[frag]=(s,t.tag)
        t.attrSet("id",frag)
    name=relative.removesuffix(".md").removesuffix("/README").replace("/","-").lower()
    return dict(name=name,raw=relative,title=title or node.stem.replace("_"," "),
                tokens=tokens,headings=headings)


def rewrite(current,dest,pages,links,inline):
    u=urlsplit(dest)
    assert not u.netloc or u.scheme
    if u.scheme:
        assert u.scheme in ["https","http","mailto"] and not inline,(current,dest)
        links["external"]+=1
        return dest
    target=((ROOT/current).parent/unquote(u.path)).resolve() if u.path else ROOT/current
    assert target.is_relative_to(ROOT) and (target.exists() or target==OUT),(current,dest)
    key=target.relative_to(ROOT).as_posix()
    if target.is_dir() and key+"/README.md" in pages:key+="/README.md"
    if key=="Review.html":return "#readme"
    if key not in pages:
        links["image" if inline else "source"]+=1
        return quote(key,safe="/._-")+(("#"+u.fragment) if u.fragment else "")
    links["page"]+=1
    page=pages[key]
    if not u.fragment:return "#"+page["name"]
    anchor=unquote(u.fragment)
    if anchor not in page["headings"]:
        print("MISSING ANCHOR",current,dest,flush=True)
        links["invalid"]+=1
    return "#"+page["name"]+"/"+quote(anchor,safe="._-")


def set_image_size(token, dest):
    """Reserve a local figure's layout before following a link to a later section."""
    path=ROOT/unquote(urlsplit(dest).path)
    with path.open("rb") as stream:
        header=stream.read(24)
    if header[:16]!=b"\x89PNG\r\n\x1a\n\x00\x00\x00\x0dIHDR":
        raise ValueError(f"Expected a local PNG with a readable header at {path}")
    width,height=struct.unpack(">II",header[16:])
    if min(width,height)<1:
        raise ValueError(f"Invalid PNG size at {path}")
    token.attrSet("width",str(width))
    token.attrSet("height",str(height))
    token.attrSet("loading","lazy")


def body(d,pages,links):
    root=d["raw"]
    for t in d["tokens"]:
        for i in t.children or []:
            if i.type in ["image","link_open"]:
                image=i.type=="image"
                k="src" if image else "href"
                dest=rewrite(root,i.attrGet(k),pages,links,image)
                i.attrSet(k,dest)
                if not dest.startswith("#"):
                    if image:set_image_size(i,dest)
                    else:
                        i.attrSet("rel","noopener noreferrer")
                        i.attrSet("target","_blank")
    output=M.renderer.render(d["tokens"],M.options,{})
    assert output.count("<table>")==output.count("</table>")
    output=output.replace("<table>",'<div class="wide" tabindex="0"><table>').replace("</table>","</table></div>")
    return output


def main():
    print("Building with",sys.version.split()[0],markdown_it.__version__)
    parsed=[parse(p) for p in included()]
    pages={v["raw"]:v for v in parsed}
    ids=[v["name"] for v in parsed]
    assert len(set(ids))==len(ids)
    templates=[]
    choices=[]
    links=Counter()
    for row in parsed:
        key,title,ref=row["name"],row["title"],row["raw"]
        content=body(row,pages,links)
        source=f'<a class="path" href="{ESC(quote(ref))}" target="_blank" rel="noopener noreferrer">{ESC(ref)}</a>'
        top=ref in TOP
        name=TOP.get(ref,title)
        group=ref.split("/")[1] if "/" in ref and not top else ""
        cat="Featured" if top else "Review" if ref.startswith("reviews/") else "Reference" if ref.startswith("literature/") else "Study"
        tag=cat+("  /  "+group.replace("_"," ") if group and ".md" not in group else "")
        choices.append(f'<a href="#{key}" data-key="{key}" class="choice"><small>{ESC(tag)}</small>{ESC(name)}</a>')
        if ref=="README.md":
            # The HTML link on this page points to this reader itself.
            content=content.replace('<a href="#readme">Open the offline reader</a> · ',"")
        templates.append(f'<template id="page-{key}" data-title="{ESC(name)}">{source}{content}</template>')
    print("pages",len(pages),"links",links)
    if links["invalid"]:raise ValueError("Check heading references before generating the reader")
    frame=(HERE/"reader_frame.html.in").read_text()
    output=(frame.replace("@@PAGES@@","\n".join(templates)).replace("@@CHOICES@@","\n".join(choices))
            .replace("@@N@@",str(len(pages))))
    assert "<script" not in "".join(templates) and "<style" not in "".join(templates)
    OUT.write_text(output)
    print("output",OUT.name,OUT.stat().st_size,hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__=="__main__":
    main()
