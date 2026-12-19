# investigations/local_rna/site_set.py
"""Form the union across four DNA discovery assignments plus ordinary annotated starts."""
from common import R,W,M,L,AUTO,LENGTHS,read,write,hash_file
from pathlib import Path
from collections import defaultdict
import re
import gzip
import json
import numpy as np
import pandas as pd
import bioframe as bf

HERE = Path(__file__).resolve().parent
RES = HERE / 'results'
STORE = W / 'retained/local_rna'
RNA = R / 'investigations/rna/tables'
ACQ = R / 'investigations/acquisition/results'
MOUSE = L / 'rnaseq/mouse'
GTF10 = MOUSE / 'gencode.vM10.annotation.gtf'
GTF25 = M / 'abc/reference/gencode.vM25.annotation.gtf.gz'
WINDOW = 5000
SEED = 2218


def site_sets():
    groups = pd.read_parquet(ACQ / 'ring_early_only.parquet')
    sites = groups[['row','chrom','center','group','distal','nearest_name']].drop_duplicates()
    assert sites.row.is_unique
    sites = sites.assign(site_id = 'r' + sites.row.astype(str), known_strand = '.')
    print('DNA groups',groups.groupby(['early','late','group','distal']).size().to_string(),flush=True)
    # Positive controls use only published control abundance and vM10 annotated coding starts.
    g = read(RNA / 'gencode_vM10_genes_bed_coordinates.tsv')
    x = read(RNA / 'salmon_adult_adjusted_normalized_counts.tsv')
    meta = read(RNA / 'public_rnaseq_biology.tsv')
    ctrl = meta.loc[(meta.stage == 'adult') & (meta.condition == 'ctrl'),'accession'].tolist()
    assert len(ctrl)==7
    x['control_mean'] = x[ctrl].mean(axis=1)
    g = g.merge(x[['gene_id','control_mean']],on='gene_id',how='inner',validate='one_to_one')
    g = g[g.chrom.isin(AUTO) & g.biotype.eq('protein_coding') & (g.end-g.start>=1000)].copy()
    g['center'] = np.where(g.strand.eq('+'),g.start,g.end-1)
    g = g[(g.center>=WINDOW) & (g.center+WINDOW<=g.chrom.map(LENGTHS))]
    g['abundance'] = pd.cut(g.control_mean,[10,40,150,600,3000],right=False)
    # Choose 40 genes in each of four expression groups, define positions before local RNA analysis.
    sel = (g.dropna(subset=['abundance']).groupby('abundance',observed=True)
           .sample(n=40,random_state=SEED))
    known = pd.DataFrame(dict(row=-1,site_id='t_'+sel.gene_id,chrom=sel.chrom,center=sel.center,
        group='TSS_control',distal=False,nearest_name=sel.gene_symbol,known_strand=sel.strand,
        control_mean=sel.control_mean,abundance=sel.abundance.astype(str)))
    sites = pd.concat([sites,known],ignore_index=True).sort_values(['chrom','center','site_id'])
    assert sites.site_id.is_unique
    assert (sites.center-WINDOW>=0).all()
    assert (sites.center+WINDOW<=sites.chrom.map(LENGTHS)).all()
    write(sites,RES/'sites.tsv')
    write(groups,RES/'membership.tsv.gz',compression='gzip')
    print('union sites',len(sites),'known starts',len(known),flush=True)
    return sites


def parse_gtf(path,sites,tag):
    """Store local gene/exon annotations and junctions whose endpoint is within 5 kb of any site."""
    sites = sites.sort_values(['chrom','center']).reset_index(drop=True)
    centers = {c: d.center.to_numpy() for c,d in sites.groupby('chrom')}
    nearby = defaultdict(list)
    exons_by_tx = defaultdict(list)
    openf = gzip.open if path.suffix=='.gz' else open
    with openf(path,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            c,src,kind,s,t,score,strand,frame,info = line.rstrip('\n').split('\t')
            if c not in centers or kind not in ('gene','exon','transcript'):continue
            a,b = int(s)-1,int(t)
            q = centers[c]
            left = q.searchsorted(a-WINDOW,side='right')
            right = q.searchsorted(b+WINDOW,side='left')
            attrs = dict(re.findall(r'(\w+) "([^"]*)"',info)) if left<right or kind=='exon' else {}
            if kind=="exon" and left<right:
                number = re.search(r"\bexon_number (\d+);",info)
                assert number is not None or "exon_number" in attrs
                if number is not None: attrs["exon_number"] = number.group(1)
            if kind=='exon':
                # GTF exons anywhere are required to know the pair even if the second exon is far away.
                exons_by_tx[(c,strand,attrs['transcript_id'])].append((a,b))
            if left<right:
                nearby[c].append((kind,a,b,strand,attrs['gene_id'],attrs['gene_name'],
                                  attrs.get('transcript_id',''),attrs.get('exon_number',''),
                                  attrs.get('gene_type',attrs.get('gene_biotype',''))))
    rows = []
    for c,d in nearby.items():
        for kind,a,b,strand,gid,name,tid,exon_number,gtype in d:
            rows.append((c,kind,a,b,strand,gid,name,tid,exon_number,gtype))
    anno = pd.DataFrame(rows,columns=['chrom','kind','start','end','strand','gene_id',
                                     'gene_name','transcript_id','exon_number','gene_type'])
    anno = anno.drop_duplicates().sort_values(['chrom','start','end','kind'])
    write(anno,RES/f'local_annotation_{tag}.tsv.gz',compression='gzip')
    junctions = set()
    for (c,strand,tid), blocks in exons_by_tx.items():
        q = centers[c]
        blocks = sorted(set(blocks))
        for (_,b),(a,_) in zip(blocks,blocks[1:]):
            if b>=a:continue
            for pos in (b,a):
                i = q.searchsorted(pos-WINDOW,side='left')
                if i<len(q) and q[i]<=pos+WINDOW:
                    junctions.add((c,strand,b,a))
                    break
    j = pd.DataFrame(sorted(junctions),columns=['chrom','strand','left','right'])
    write(j,RES/f'known_junctions_{tag}.tsv.gz',compression='gzip')
    print(tag,'annotation records',len(anno),'known local junctions',len(j),flush=True)
    return anno


def context(sites,anno,tag):
    """A central 1 kb region is wholly/partially intragenic, intergenic or overlapped by both strands."""
    records=[]
    for row in sites.itertuples():
        a=anno[(anno.chrom==row.chrom) & (anno.start<row.center+2000) & (anno.end>row.center-2000)]
        core = a[(a.start<row.center+500)&(a.end>row.center-500)]
        g = core[core.kind.eq('gene')]
        ext = a[a.kind.eq('gene')]
        e = core[core.kind.eq('exon')]
        t = a[a.kind.eq('transcript')].copy()
        t['tss'] = np.where(t.strand.eq('+'),t.start,t.end-1)
        t['distance'] = np.abs(t.tss-row.center)
        first = e[e.exon_number.astype(str).eq('1')]
        rec={'site_id':row.site_id}
        for strand,st in [('+','plus'),('-','minus')]:
            gg=g[g.strand.eq(strand)]
            rec[f'n_gene_{st}']=gg.gene_id.nunique()
            rec[f'genes_{st}']=','.join(sorted(gg.gene_name.unique()))
            rec[f'n_gene_full_{st}']=gg.loc[(gg.start<=row.center-500)&(gg.end>=row.center+500),'gene_id'].nunique()
            rec[f'n_gene_2kb_{st}']=ext.loc[ext.strand.eq(strand),'gene_id'].nunique()
            rec[f'n_exon_{st}']=len(e[e.strand.eq(strand)])
            rec[f'n_first_{st}']=len(first[first.strand.eq(strand)])
            rec[f'tss_{st}']=t.loc[t.strand.eq(strand),'distance'].min()
        records.append(rec)
    d=pd.DataFrame(records)
    both=(d.n_gene_plus>0)&(d.n_gene_minus>0)
    d['core_context']=np.select([both,d.n_gene_plus>0,d.n_gene_minus>0],['both','plus','minus'],default='none')
    d['intronic_no_exon']=((d.n_gene_full_plus==1)&(d.n_gene_minus==0)|
                            (d.n_gene_full_minus==1)&(d.n_gene_plus==0))&((d.n_exon_plus+d.n_exon_minus)==0)
    d['intergenic_2kb']=(d.n_gene_2kb_plus+d.n_gene_2kb_minus)==0
    write(d,RES/f'context_{tag}.tsv')
    return d


if __name__=='__main__':
    sites=site_sets()
    inputs = []
    for tag,p in [('M25',GTF25),('M10',GTF10)]:
        print('input',p,flush=True)
        inputs.append(dict(version=tag,path=str(p),sha256=hash_file(p),bytes=p.stat().st_size))
        a=parse_gtf(p,sites,tag)
        context(sites,a,tag)
    inputs.append(dict(version='membership',path=str(ACQ/'ring_early_only.parquet'),
                       sha256=hash_file(ACQ/'ring_early_only.parquet'),bytes=(ACQ/'ring_early_only.parquet').stat().st_size))
    write(pd.DataFrame(inputs),RES/'annotation_inputs.tsv')
