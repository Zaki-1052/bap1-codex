# synthesis/code/reader_test.py
"""Check links, source digests and navigation of the Phase 2 offline reader."""
import csv
import hashlib
from html.parser import HTMLParser
import importlib.util
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import unquote,urlsplit
from PIL import Image

if not __debug__:
    raise RuntimeError("Run without Python optimization.")
ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/'Synthesis.html'
OUT=Path(os.environ['TMPDIR'])
spec=importlib.util.spec_from_file_location("prior",ROOT/'code/review/reader_test.py')
prior=importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)

def static_test(page):
    marks=prior.Targets()
    marks.feed(page)
    marks.close()
    with (ROOT/'synthesis/data/reader.tsv').open() as f:
        manifest=list(csv.DictReader(f,delimiter='\t'))
    assert set(r['id'] for r in manifest)==set(marks.pages)
    assert len(marks.pages)==len(manifest)==75
    for r in manifest:
        src=ROOT/r['source']
        assert src.is_file() and hashlib.sha256(src.read_bytes()).hexdigest()==r['sha256'],r
    for target in marks.internal:
        key,sep,section=target.partition('/')
        assert key in marks.pages and (not sep or section in marks.pages[key]),target
    assert len(marks.png)>12
    print(len(manifest),'source files and hashes,',len(marks.internal),'internal links,',
          len(marks.sources),'unique local files and directories,',len(marks.png),'image dimensions')
    # Parse just the legacy targets used. The two HTML documents coexist.
    older=(ROOT/'Review.html').read_text()
    oldrefs=re.findall(r'href="Review.html#([^"]+)"',page)
    for ref in set(oldrefs):
        key,sep,section=unquote(ref).partition('/')
        doc=older.split('<template id="page-'+key+'"',1)
        assert len(doc)==2 and (not sep or 'id="'+section+'"' in doc[1].split('</template>',1)[0]),ref
    assert len(oldrefs)>600
    print(len(oldrefs),'historical reader links including section targets')
    assert all(x not in page for x in ['<script src=','<iframe','<img src="http','<link rel="stylesheet"'])
    print('No remote images, scripts or style sheets')

TEST=r'''
<script>
(function(){
 let pass=false,report=[];
 function check(q,label){if(!q)throw Error(label);report.push(label)}
 try{
   check(pages.size===75 && items.length===75 && active==="synthesis","75 tabs, report first");
   check(article.querySelectorAll("img").length===5 && toc.options.length>12,"five figures and selector");
   check(article.querySelector('a[href="synthesis/genes.html#Ank3/Adult/H"]'),"locus links");
   if(innerWidth<870){
       byId('mobile').click();
       check(getComputedStyle(byId('drawer')).display!=='none',"mobile menu");
       byId('backdrop').click();
       check(!document.body.classList.contains("menu"),"mobile return");
   }
   function open(path){
     history.replaceState(null,"","#"+path);render();
     check(active===path.split('/')[0] && !!article.querySelector('h1'),path);
     check(document.body.scrollWidth<=innerWidth+2 && article.scrollWidth<=article.clientWidth+2,"width");
   }
   open("synthesis/what-i-would-measure-next");
   const h=article.querySelector("#what-i-would-measure-next").getBoundingClientRect();
   check(scrollY>700 && h.top>=50 && h.top<145,"jump after figure");
   open("synthesis-papers");open("synthesis-hic");open("synthesis-guide");open("investigations-gene_contacts-scale");
   open("reviews-fable_review");
   check(article.querySelector(".historical") && article.querySelector('a[href="synthesis/earlier/cg_mch_correlation.tsv"]'),"archival note and local copy");
   open("opus_report");open("reviews-synthesis_contacts-versions");open("memory-hypotheses/phase-2-biological-synthesis");
   check(scrollY>700,"later register");
   seek.value="5hmCG Kirrel3";search();
   check(items.some(a=>a.hidden)&&items.some(a=>!a.hidden&&a.dataset.key==="synthesis"),"search");
   seek.value="zMissingExamplex";search();check(items.every(a=>a.hidden),"no match");
   seek.value="";search();check(items.every(a=>!a.hidden),"reset");
   open("synthesis");
   check(scrollY===0,"top");
   pass=true;
 } catch(e){report.push("ERROR "+e);}
 const pane=document.createElement("pre");
 pane.style="position:fixed;z-index:500;inset:0;background:"+(pass?"#136b43":"#982d38")+";font:13px sans-serif;color:white;white-space:pre-wrap;margin:0;padding:12px";
 pane.textContent=report.join("\n");document.body.appendChild(pane);
})();
</script>
'''

def show(src,folder,view,width,url):
    profile=folder/'profile'
    profile.mkdir()
    env=os.environ.copy()
    env.update(HOME=str(folder),XDG_RUNTIME_DIR=str(folder),MOZ_HEADLESS='1')
    dest=OUT/f'new_reader_{view}_{width}.png'
    run=subprocess.run(['firefox','--headless','--profile',str(profile),'--window-size',f'{width},1210',
                     '--screenshot',str(dest),src.as_uri()+url],env=env,check=True,timeout=80,capture_output=True)
    print('Firefox',view,width,'exit',run.returncode,'diagnostics',len(run.stdout),len(run.stderr),flush=True)
    with Image.open(dest) as im:
        if view=='test':
            assert im.getpixel((4,4))[:3]==(19,107,67),dest
            print('PASS navigation, section jumps, search, layout, version labels and shortcuts',flush=True)

if __name__=='__main__':
    page=SOURCE.read_text()
    print('Reader',hashlib.sha256(SOURCE.read_bytes()).hexdigest())
    static_test(page)
    for width in [1310,390]:
        for view in ['test','visual']:
            with TemporaryDirectory(dir=OUT) as f:
                folder=Path(f)
                path=SOURCE
                if view=='test':
                    path=folder/'copy.html'
                    path.write_text(page.replace('</body>',TEST+'</body>'))
                show(path,folder,view,width,'')
