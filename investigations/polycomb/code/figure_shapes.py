# investigations/polycomb/code/figure_shapes.py
"""Recover the actual archived geometry of the paper's Fig. S5 and its candidate PCA files."""
from collections import Counter
from pathlib import Path
import re
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd
import pymupdf

from helpers import DPA,M,TAB,hash_file,one,read,write
from gene_sets import PATH,FIGURE

ORDER=['initial','v2','v3']


def to_rgb(v):
    if v is None:
        return '-'
    return ','.join(str(int(round(a*255))) for a in v)


def archive(tag):
    base=PATH[tag].parent
    f=base/(base.name+'_PCA_plot.svg')
    hm=base/(base.name+'_heatmapcondition_plot.svg')
    assert f.is_file() and hm.is_file()
    entries=[f,hm,PATH[tag]]
    root=ET.parse(f)
    points=[]
    # The vector source represents the two samples' groups as colored
    # Bezier circles. Their decoded centers are independent of image resampling.
    for node in root.iter():
        if not node.tag.endswith('}path') or node.get('fill-rule')!='nonzero' or node.get('stroke-width'):
            continue
        data=node.get('d')
        if ' C ' not in data:
            continue
        vals=np.array([float(v) for v in re.findall(r'[+-]?\d+(?:\.\d+)?',data)]).reshape(-1,2)
        x,y=(vals.min(axis=0)+vals.max(axis=0))/2.
        a,b=np.ptp(vals,axis=0)
        if abs(a-13.5)>.05 or abs(b-13.5)>.05:
            continue
        points.append(dict(archive=tag,color=node.get('fill'),x=x,y=y,width=a,height=b))
    print(tag,'PCA circles',len(points),pd.DataFrame(points).to_string(index=False),flush=True)
    heat=ET.parse(hm)
    dims=[]
    for node in heat.iter():
        if not node.tag.endswith('}path') or node.get('fill-rule')!='nonzero':
            continue
        data=node.get('d')
        values=re.findall(r'[+-]?\d+(?:\.\d+)?',data)
        if len(values)<8 or len(values)%2:
            continue
        vals=np.asarray(values,dtype='f8').reshape(-1,2)
        low=vals.min(axis=0)
        high=vals.max(axis=0)
        dims.append([*low,*high,*np.round(high-low,1)])
    q=pd.DataFrame(dims,columns=['x0','y0','x1','y1','width','height'])
    print('common heatmap geometry',q.groupby(['width','height']).size().sort_values(ascending=False).head(8).to_string())
    print('coordinates repeated most often',q.x0.value_counts().head(12).to_dict())
    print('features per column',q.groupby('x0').y0.nunique().sort_values(ascending=False).head(12).to_dict())
    write(q.assign(archive=tag),TAB/f'figure_heatmap_{tag}.tsv.gz')
    return points,entries


def graphics():
    pdf=pymupdf.open(filename=str(FIGURE),filetype='pdf')
    assert len(pdf)==1
    page=pdf[0]
    print('PyMuPDF',pymupdf.__version__,'page',page.rect,flush=True)
    text=page.get_text('words')
    words=pd.DataFrame(text,columns=['x0','y0','x1','y1','word','block','line','token'])
    write(words,TAB/'figure_s5_labels.tsv')
    print('figure words',words[['word','x0','y0']].round(2).to_string(index=False))
    records=[]
    for j,item in enumerate(page.get_drawings()):
        a,b,c,d=item['rect']
        color=to_rgb(item.get('color'))
        fill=to_rgb(item.get('fill'))
        bins=Counter(p[0] for p in item['items'])
        records.append(dict(j=j,sequence=item['seqno'],kind=item['type'],edge=color,fill=fill,
                       x0=a,y0=b,x1=c,y1=d,width=c-a,height=d-b,parts=len(item['items']),
                       curves=bins['c'],lines=bins['l'],rectangles=bins['re']))
    t=pd.DataFrame(records)
    write(t,TAB/'figure_s5_vectors.tsv.gz')
    print('objects',len(t))
    print('top colors',t.groupby(['kind','edge','fill']).size().sort_values(ascending=False).head(30).to_string())
    print('A potential markers')
    print(t[(t.x0<220)&(t.y0<175)&(t.width.between(3,9))&(t.height.between(3,9))].head(30).round(3).to_string(index=False))
    print('D long vectors')
    print(t[t.y0.gt(410)&t.width.gt(20)].head(42).round(3).to_string(index=False))
    q=t[t.y0.gt(410)]
    print('D colors',q.groupby(['kind','edge','fill']).size().sort_values(ascending=False).head(14).to_string())
    pdf.close()


if __name__=='__main__':
    points=[]
    inputs=[FIGURE,DPA/'diffbind_peaklist_summits_false.R',DPA/'ap_ml_diffbind_peaklist_summits_false.R']
    for label in ORDER:
        entries,files=archive(label)
        points.extend(entries)
        inputs.extend(files)
    write(pd.DataFrame(points),TAB/'figure_pca_points.tsv')
    write(pd.DataFrame([dict(path=f,bytes=f.stat().st_size,sha256=hash_file(f)) for f in inputs]),
          TAB/'figure_s5_files.tsv')
    graphics()
