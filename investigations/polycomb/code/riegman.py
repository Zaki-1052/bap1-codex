# investigations/polycomb/code/riegman.py
"""Recover independent P7 progenitor promoter contacts, verifying restriction boundaries in mm10."""
from helpers import *
from regions import genes
from io import BytesIO
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import pysam
import re
import importlib.metadata as versions
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

INPUT=RET/'riegman'
CONTACTS=INPUT/'contacts.parquet'

def parse_site(x,prefix):
    vals=x.str.extract(r'^(chr[0-9XYM]+):(\d+)-(\d+)$')
    assert not vals.isna().any().any()
    s=vals[1].astype('int64')-1
    e=vals[2].astype('int64')
    assert ((s>=0)&(s<e)).all()
    return pd.DataFrame({prefix+'_chrom':vals[0],prefix+'_start':s,prefix+'_end':e})

def restrictions(all_data):
    fragments=pd.concat([all_data[[tag+'_'+a for a in COLUMNS]].rename(columns={tag+'_'+a:a for a in COLUMNS}) for tag in ['bait','pif']],ignore_index=True)
    fragments=fragments.drop_duplicates().sort_values(COLUMNS)
    assert not fragments.duplicated(['chrom','start']).any()
    rows=[]
    for chrom,d in fragments.groupby('chrom'):
        if chrom not in AUTO:continue
        with pysam.FastaFile(str(FA)) as f:sequence=f.fetch(chrom)
        # Look for the HindIII motif where the BED boundary should be after the first base.
        left=[i for i in d.start if i>0]
        right=[i for i in d.end if i<len(sequence)]
        assert d.end.max()<=len(sequence)
        for side,positions in [('start',left),('end',right)]:
            for shift in [-1,0,1]:
                n=sum(sequence[i+shift-1:i+shift+5]=='AAGCTT' for i in positions)
                rows.append([chrom,side,shift,n,len(positions)])
    out=pd.DataFrame(rows,columns=['chrom','side','shift','matches','tested'])
    write(out,TAB/'riegman_boundaries.tsv')
    print(out.groupby(['side','shift'])[['matches','tested']].sum())
    assert (out.query('shift==0').matches==out.query('shift==0').tested).all()

def read_tables():
    for r in read(TAB/'riegman_sources.tsv').itertuples(index=False):
        assert hash_file(INPUT/r.retained_file)==r.sha256
    r=ET.parse(INPUT/'europepmc.xml').getroot()
    assert r.find('.//article-version[@article-version-type="number"]').text=='2'
    print('pandas',pd.__version__,'openpyxl',versions.version('openpyxl'),'pysam',pysam.__version__)
    with ZipFile(INPUT/'supplement.zip') as z:
        x,y=[pd.read_excel(BytesIO(z.read(f'EMS198253-supplement-Suppl_Table_{n}.xlsx')),engine='openpyxl') for n in (2,3)]
    assert len(x)==106589 and len(y)==13650
    assert x.iloc[:,-1].isna().all()
    x=x.iloc[:,:-1].copy()
    print('ID counts',len(x),x.interaction_ID.nunique(),len(y),y.interaction_ID.nunique())
    a=x.set_index("interaction_ID").reindex(y.interaction_ID)
    b=y.set_index("interaction_ID")
    assert not a.bait_position.isna().any()
    for f in b.columns:
        bad=a[f].ne(b[f])
        print("by interaction_ID",f,bad.sum(),list(zip(a.loc[bad,f].to_numpy()[:3],b.loc[bad,f].to_numpy()[:3])))
    assert a.bait_position.equals(b.bait_position) and a.PIF_position.equals(b.PIF_position)
    x["active"]=x.interaction_ID.isin(y.interaction_ID)
    assert x.active.sum()==len(y)
    x=pd.concat([x,parse_site(x.bait_position,'bait'),parse_site(x.PIF_position,'pif')],axis=1)
    assert x.bait_chrom.eq(x.pif_chrom).all()
    print(x.interaction_type.value_counts())
    print('named chromosome counts',x.bait_chrom.value_counts())
    dist=abs(x.bait_start+x.bait_end-x.pif_start-x.pif_end)/2
    print('distance error', (x.interaction_absolute_distance-dist).value_counts().head(10))
    assert (x.interaction_absolute_distance-dist).abs().max()<=1
    restrictions(x)
    x.to_parquet(CONTACTS,compression='zstd',index=False)
    return x

def study(x):
    # Establish which promoter or partner intersects each gene, independent of submitted annotations.
    g=genes()
    a=g[g.chrom.eq('chr9')&g.start.lt(92000000)&g.end.gt(90500000)].copy()
    t=read(R/'investigations/rna/tables/gencode_vM10_genes_bed_coordinates.tsv')
    print('vM10 annotation',t.columns)
    write(a,TAB/'zic_region_genes.tsv')
    q=x[x.bait_chrom.eq('chr9')].copy()
    selected=['Zic1','Zic4','Gm29478','Gm28703']
    for name in selected:
        g=a[a.name.eq(name)]
        assert len(g)==1
        tss=g.tss.iloc[0]
        for part in ['bait','pif']:
            q[part+'_'+name]=(tss>=q[part+'_start'])&(tss<q[part+'_end'])
    for label,p in [('peakA',91405758),('peakB',91409943),('abc',90693310)]:
        for part in ['bait','pif']:
            q[part+'_'+label]=(p>=q[part+'_start'])&(p<q[part+'_end'])
    q=q[q.filter(regex='^(bait|pif)_(Zic|Gm|peak|abc)').any(axis=1)]
    print(q[['bait_position','PIF_position','active','interaction_absolute_distance','bait_ensembl_transcript_name']].sort_values('interaction_absolute_distance').to_string(index=False))
    write(q.sort_values('interaction_absolute_distance'),TAB/'zic_riegman.tsv')

if __name__=='__main__':
    study(read_tables())
