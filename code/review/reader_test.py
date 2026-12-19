# code/review/reader_test.py
"""Check every local target and exercise navigation in a private Firefox profile in scratch.

Run after generating Review.html. The rendered copy adds a test script and reports a fixed
color only if all checks passed. It does not open links or start a local web server.
"""
from html.parser import HTMLParser
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import unquote, urlsplit
import hashlib
import os
import shutil
import subprocess

from PIL import Image

BASE = Path(__file__).resolve().parents[2]
PAGE = BASE / "Review.html"


class Targets(HTMLParser):
    def __init__(self):
        super().__init__()
        self.internal = []
        self.pages = {}
        self.key = None
        self.sources = set()
        self.png = {}

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if tag == "template":
            self.key = values["id"].removeprefix("page-")
            assert self.key not in self.pages
            self.pages[self.key] = set()
        if self.key and "id" in values and tag != "template":
            assert values["id"] not in self.pages[self.key]
            self.pages[self.key].add(values["id"])
        if tag not in ["a", "img"]:
            return
        url = values["href" if tag == "a" else "src"]
        if url.startswith("#"):
            self.internal.append(unquote(url[1:]))
            return
        u = urlsplit(url)
        if u.scheme:
            assert u.scheme in ["http", "https", "mailto"] and tag != "img"
            return
        f = (BASE / unquote(u.path)).resolve()
        assert f.is_relative_to(BASE) and f.exists(), url
        self.sources.add(f)
        if tag == "img":
            if f not in self.png:
                with Image.open(f) as image:
                    self.png[f] = image.size
            assert self.png[f] == (int(values["width"]), int(values["height"]))

    def handle_endtag(self, tag):
        if tag == "template":
            self.key = None

    def check(self):
        for link in self.internal:
            page, sep, section = link.partition("/")
            assert page in self.pages, link
            if sep:
                assert section in self.pages[page], link
        assert len(self.pages) >= 270 and len(self.png) > 100
        print(len(self.pages), "pages,", len(self.internal), "page or section links,",
              len(self.sources), "unique local targets,", len(self.png), "unique image dimensions verified")


# Firefox's built-in screenshot mode draws from the document origin even after a scroll.
# Read actual viewport positions in the page to check scrolling with lazy images present.
TEST = r"""
<script>
(function(){
 const results=[];
 function require(value, label) {
   if(!value) throw Error(label);
   results.push(label);
 }
 let ok=false;
 try {
  require(pages.size===items.length && pages.size>270,"document index");
  require(active==="findings","scientific report");
  const block=article.querySelector("#histones-and-rna");
  const top=block.getBoundingClientRect().top;
  require(scrollY>500 && top>=54 && top<150, "jump to later heading (top "+top+", y "+scrollY+")");
  require(toc.options.length>12 && toc.querySelector('option[value="strand-evidence"]'),"section selector");
  require(article.scrollWidth<=article.clientWidth+2, "content fits");
  require(document.body.scrollWidth<=window.innerWidth+2,"no horizontal overflow");
  if (innerWidth < 870) {
    byId("mobile").click();
    require(document.body.classList.contains("menu") && getComputedStyle(byId("drawer")).display!=="none","open index");
    byId("backdrop").click();
    require(!document.body.classList.contains("menu"),"close index");
  }
  seek.value="H2AK119ub RING1B";
  seek.dispatchEvent(new Event("input"));
  require(items.some(a=>a.hidden) && items.some(a=>!a.hidden && a.dataset.key==="findings"),"two-term search");
  seek.value="zzxemptyzze";
  seek.dispatchEvent(new Event("input"));
  require(items.every(a=>a.hidden),"no matches");
  seek.value="";
  seek.dispatchEvent(new Event("input"));
  require(items.every(a=>!a.hidden),"reset search");
  for(const target of ["verification/inspect-the-exact-regions","reviews-final","readme"]){
    history.replaceState(null,"","#"+target);
    render();
    require(active===target.split("/")[0] && article.querySelector("h1"), "open "+target);
    require(document.body.scrollWidth<=innerWidth+2,"page width");
  }
  require(scrollY===0 && article.querySelector('img[width][height]'),"top and figure");
  ok=true;
 } catch (error) {
   results.push("FAIL "+String(error));
 }
 const pane=document.createElement("pre");
 pane.style="position:absolute;z-index:100;inset:0 auto auto 0;margin:0;padding:20px;width:100%;height:800px;"+
    "color:white;white-space:pre-wrap;background:"+(ok?"#0c6756":"#992531");
 pane.textContent=results.join("\n");
 document.body.appendChild(pane);
})();
</script>
"""


def browser(markup, width, home):
    folder = home / str(width)
    folder.mkdir(mode=0o700)
    profile = folder / "profile"
    profile.mkdir()
    png = folder / "check.png"
    src = folder / "copy.html"
    assert markup.count("</body>") == 1
    src.write_text(markup.replace("</body>", TEST + "</body>"))
    env = os.environ.copy()
    env.update(HOME=str(folder), XDG_RUNTIME_DIR=str(folder), MOZ_HEADLESS="1")
    subprocess.run(["firefox", "--headless", "--profile", str(profile), "--window-size", f"{width},920",
                    "--screenshot", str(png), src.as_uri() + "#findings/histones-and-rna"],
                   env=env, check=True, timeout=45)
    with Image.open(png) as f:
        pixel = f.getpixel((12, 12))[:3]
    if pixel != (12, 103, 86):
        name = home.parent / f"reader_failure_{width}.png"
        shutil.copyfile(png, name)
        raise ValueError(f"Check rendering or test status at {name} ({pixel})")
    print("PASS browser navigation and sizing at", width, "px")


if __name__ == "__main__":
    data = PAGE.read_text()
    print("Reader SHA-256", hashlib.sha256(PAGE.read_bytes()).hexdigest())
    parser = Targets()
    parser.feed(data)
    parser.close()
    parser.check()
    with TemporaryDirectory(prefix="local_reader_", dir=Path(os.environ["WORK"]) / "scratch") as tmp:
        for width in [1280, 390]:
            browser(data, width, Path(tmp))
