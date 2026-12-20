# synthesis/code/explore_test.py
"""Check embedded values, row selection, exported fields and actual local browser navigation."""
import base64
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from PIL import Image

ROOT=Path(__file__).resolve().parents[2]
SYN=ROOT/'synthesis'
DATA=ROOT/'investigations/gene_contacts/results'
SRC=SYN/'genes.html'
SCRATCH=Path(os.environ['TMPDIR'])
if not __debug__:
    raise RuntimeError('Run without Python optimization')

def check_values(page):
    meta=json.loads(re.search(r'id="library">(.*?)</script>',page).group(1))
    payload=re.search(r'id="records">(.*?)</script>',page).group(1)
    a=np.frombuffer(base64.b64decode(payload,validate=True),dtype='<f4').reshape(-1,57)
    genes=pd.DataFrame(meta['genes'])
    assert len(a)==62567 and len(genes)==2922 and genes.bins.sum()==len(a)
    assert meta['stride']==57*4*4//3
    assert np.array_equal(genes.row,np.r_[0,genes.bins.cumsum().values[:-1]])
    assert meta['libraries']==pd.read_table(ROOT/'investigations/acquisition/results/libraries.tsv').sample_id.tolist()
    frame=pd.DataFrame(a,columns=meta['fields'])
    frame['chrom']=genes.chrom.to_numpy().repeat(genes.bins)
    frame['gene']=genes.gene.to_numpy().repeat(genes.bins)
    frame['start']=(frame.offset.astype('int64')*5000)
    coords=['gene','chrom','start']
    k=pd.MultiIndex.from_frame(frame[coords])
    assert k.is_unique
    def fetch(name):
        t=pd.read_parquet(DATA/f'{name}.parquet',use_threads=False)
        if name=='scale_weights':
            t=t.loc[t.reference=='ac20']
        return t.set_index(coords).loc[k]
    grid=fetch('grid')
    np.testing.assert_array_equal(grid.n,frame.n)
    cols=[f'{m}{i}' for m in 'MHT' for i in range(16)]
    np.testing.assert_array_equal(frame[cols].to_numpy(),grid[cols].to_numpy())
    np.testing.assert_array_equal(frame.tier,np.sign(fetch('scale_weights').within))
    state=fetch('states')
    ranks=['d_adult_ub','d_adult_ac','d_adult_atac','d_adult_me3']
    np.testing.assert_allclose(frame[ranks],state[ranks],atol=1e-5)
    assert np.array_equal(state.name,genes.symbol.to_numpy().repeat(genes.bins))
    np.testing.assert_allclose(frame.P20,np.exp2(fetch('scale_input').ac20)-.05,atol=1e-6)
    src=fetch('secondary')
    np.testing.assert_allclose(frame.P21,np.log2((src.P21_IP+.01)/(src.P21_input+.01)),atol=1e-6)
    print('All positions, ranks, H3K27ac scores, sample IDs and',len(grid)*48,'bin fractions recovered.')
    # A browser can test its own delimited output without a download permission.
    g=genes.set_index('symbol').loc['Ank3']
    ss=frame[frame.gene==g.gene].iloc[2]
    values=ss[cols].to_numpy('f8').reshape(3,16)
    expected=np.r_[values.ravel(),100*values[1]/(values[0]+values[1])]
    return dict(pos=int(ss.start),dna=expected.tolist())

MESSAGE=r'''
<script>
(function(){
 let good=false,log=[];
 function test(x,n){if(!x)throw Error(n);log.push(n);}
 try{
  const d=@@EXPECTED@@;
  test(gene.symbol==="Kirrel3" && rows.length===109,"direct link");
  test(age==="Adult" && metric==="H" && el("summaryText").textContent.includes("1.84"),"loaded values");
  test(document.body.scrollWidth<=innerWidth+2 && el("plot").scrollWidth<=el("plot").clientWidth+2,"fit");
  el("find").value="aNk3";el("find").dispatchEvent(new Event('input'));
  test(gene.symbol==="Ank3" && rows.length===124,"case insensitive selection");
  el("age").value="P12";el("age").dispatchEvent(new Event("change"));
  el("measure").value="F";el("measure").dispatchEvent(new Event("change"));
  test(el("summaryText").textContent.includes("0.38") && location.hash==="#Ank3/P12/F","age and ratio");
  el("bin").value="2"; el("bin").dispatchEvent(new Event('input')); el("next").click();
  test(focus===2 && rows[focus].start===d.pos && el("pools").querySelectorAll("tbody tr").length===4,"position and pools");
  const out=tabContent().trim().split('\n').map(r=>r.split('\t'));
  test(out.length===125 && out.every(v=>v.length===77),"export shape");
  test(+out[3][3]===d.pos && out[3].slice(13).every((v,i)=>Math.abs(+v-d.dna[i])<1e-8),"all exported metrics and pools at bin 3");
  el("zoom").click();
  test(el("plot").scrollWidth>el("plot").clientWidth,"zoom in");
  el("zoom").click();test(el("plot").scrollWidth<=el("plot").clientWidth+2,"fit again");
  el("find").value="zzzNoSuchTest";el("find").dispatchEvent(new Event('input'));
  test(!el("notice").hidden && el("genes").disabled,"explicit missing");
  el("find").value="ENSMUSG00000040797";el("find").dispatchEvent(new Event('input'));
  test(gene.symbol==="Iqsec3" && el("notice").hidden,"gene ID selection");
  document.querySelector('[data-name="Slit3"]').click();
  test(gene.symbol==="Slit3" && rows.length===116,"example switch");
  for (let code of ["H","F","T","M"]){
    el("measure").value=code;el("measure").dispatchEvent(new Event("change"));
    test(!el("summary").textContent.includes("NaN") && !el("pools").textContent.includes("NaN"),code+" values");
  }
  test(document.body.scrollWidth<=innerWidth+2,"layout");
  const pick=names.reduce((a,b)=>a.bins>b.bins?a:b);
  choose(pick.symbol);test(rows.length===275 && el("summary").textContent.length>50,"longest gene");
  good=true;
 } catch(e){log.push("ERROR "+e);}
 let pane=document.createElement("pre");
 pane.style="position:fixed;inset:0;z-index:500;background:"+(good?"#136b43":"#982d38")+";font:16px sans-serif;color:#fff;white-space:pre-wrap;padding:26px;margin:0";
 pane.textContent=log.join("\n");document.body.appendChild(pane);
})();
</script>
'''

def render(src,view,width,profile,out):
    env=os.environ.copy()
    env.update(HOME=str(profile),XDG_RUNTIME_DIR=str(profile),MOZ_HEADLESS='1')
    prof=profile/'profile'
    prof.mkdir()
    h=950 if view=='test' else 1260 if width>900 else 1930
    run=subprocess.run(['firefox','--headless','--profile',str(prof),'--window-size',f'{width},{h}',
                        '--screenshot',str(out),src.as_uri()+'#'+('Ank3/P12/F' if view=='visual' and width<800 else 'Kirrel3/Adult/H')],
                       check=True,capture_output=True,text=True,env=env,timeout=60)
    print('Firefox',view,width,'exit',run.returncode,'diagnostics',len(run.stdout),len(run.stderr))
    if view=='test':
        with Image.open(out) as im:
            if im.getpixel((5,5))[:3]!=(19,107,67):
                raise AssertionError('Check screenshot at '+str(out))
        print('PASS selection, plot size, search, measurements, 64 exported values, zoom and gene changes')

if __name__=='__main__':
    print('viewer',hashlib.sha256(SRC.read_bytes()).hexdigest())
    page=SRC.read_text()
    fields=check_values(page)
    for width in (1320,390):
        for view in ('test','visual'):
            with TemporaryDirectory(dir=SCRATCH) as t:
                home=Path(t)
                target=SRC
                if view=='test':
                    target=home/'test.html'
                    target.write_text(page.replace('</body>',MESSAGE.replace('@@EXPECTED@@',json.dumps(fields))+'</body>'))
                render(target,view,width,home,SCRATCH/f'genes_{view}_{width}.png')
