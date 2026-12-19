# reviews/paper_null_critique/verify.py
"""Check the two footprint results via BEDTools and a direct start enumeration."""
import csv
import gzip
import math
import os
from pathlib import Path
import subprocess
import tempfile

out = Path(__file__).resolve().parent
lab = Path(os.environ.get('LAB_RS','/data2/rs_256'))
run = lab/'workdir/overlap/runs/261101_HM_in_loops/beds'
mask = lab/'workdir/Func_annotation_v2/mm10_permutation_mask.bed'
bt = Path(os.environ['MARINER'])/'bin/bedtools'
binary = Path(os.environ['TMPDIR'])/'scan_starts'
chroms = ['chr'+str(c) for c in range(1,20)]

def launch(*cmd, data=None):
    return subprocess.run(cmd,input=data,text=True,check=True,stdout=subprocess.PIPE).stdout

def clean(name):
    return launch(bt,'intersect','-a',run/(name+'.bed'),'-b',mask,'-v')

def parse(bed):
    for line in bed.splitlines():
        c,a,b=line.split()
        assert c in chroms and 0<=int(a)<int(b)
        yield c,int(a),int(b)

def reduce(bed):
    ordered=''.join(f'{c}\t{a}\t{b}\n' for c,a,b in sorted(parse(bed)))
    return launch(bt,'merge','-i','stdin',data=ordered)

def verify(scratch):
    print(launch(bt,'--version'))
    pool=[clean(k+'_consensus') for k in ['K27ac','ATAC','K27me3','K119ub']]
    ac=reduce(pool[0])
    merged=reduce(''.join(pool))
    a=scratch/'acet.bed'
    a.write_text(ac)
    b=scratch/'target.bed'
    b.write_text(reduce(clean('loops_up')))
    q=launch(bt,'intersect','-a','stdin','-b',a,'-u','-f','1.0',data=clean('K27ac_up'))
    hits=launch(bt,'intersect','-a','stdin','-b',b,'-u',data=q)
    n,nh=len(list(parse(q))),len(list(parse(hits)))
    width=max(j-i for c,i,j in parse(q))
    assert sum(j-i for c,i,j in parse(merged))==181479731
    with gzip.open(out/'acetylation_opportunities.tsv.gz','rt') as f:
        op={(r['chrom'],int(r['start']),int(r['end'])):r for r in csv.DictReader(f,delimiter='\t')}
    assert len(op)==n and set(op)==set(parse(q))
    positive=set(parse(hits))
    for pos,r in op.items():
        assert int(r['width'])==pos[2]-pos[1] and (r['hits_loops_up']=='True')==(pos in positive)
    overlapping=scratch/'other.bed'
    overlapping.write_text(reduce(''.join(pool[1:])))
    shared=launch(bt,'intersect','-a',a,'-b',overlapping)
    print('H3K27ac bp shared with the other three assays',sum(j-i for c,i,j in parse(shared)))

    def direct(key,space,scope):
        file_space = scratch/'footprint.bed'
        file_space.write_text(''.join(f'{c}\t{i}\t{j}\n' for c,i,j in parse(space) if scope in (c,None)))
        res=launch(binary,file_space,b,str(width))
        stats=[tuple(map(int,line.split())) for line in res.splitlines()]
        assert all(k==m+1 and 0<=y<=x for m,(k,x,y) in enumerate(stats))
        tag=key+('_chr' if scope is not None else '')
        for (c,i,j),row in op.items():
            if scope in (c,None):
                assert stats[j-i-1]==(j-i,int(row[tag+'_starts']),int(row[tag+'_hits']))
        return math.fsum(stats[j-i-1][2]/stats[j-i-1][1] for c,i,j in parse(q) if scope in (c,None))

    ref=list(csv.DictReader((out/'acetylation_space.tsv').open(),delimiter='\t'))
    assert len(ref)==2
    for r in ref:
        assert r['pool'] in ['K27ac','pooled']
        assert n==int(r['supported_n']) and nh==int(r['supported_hits'])
        space=ac if r['pool']=='K27ac' else merged
        all_expected=direct(r['pool'],space,None)
        chr_expected=math.fsum(direct(r['pool'],space,c) for c in chroms)
        print(r['pool'], 'bp',sum(j-i for c,i,j in parse(space)), 'observed',nh,n,
              'direct pooled',all_expected,'direct by chromosome',chr_expected)
        assert abs(all_expected-float(r['legal_mean']))<1e-8 and abs(chr_expected-float(r['legal_chrom_mean']))<1e-8

    # Compare all reconstructed integer margins for the six H3K27ac loss rows.
    f=lab/'hic/cool/paper/Figure1_domain_remodeling/results/panelC_overlap/HM_in_TAD_cmpt_fullpeak_combined_results.csv'
    rows={x['TargetSet']:x for x in csv.DictReader(f.open()) if x['QuerySet']=='K27ac_down'}
    recomputed=list(csv.DictReader((out/'acetylation_parents.tsv').open(),delimiter='\t'))
    assert len(recomputed)==6
    for row in recomputed:
        src=rows[row['target']]
        assert row['staged_count']==row['parent_count']==src['observed']
        assert row['n_query']==src['n_query'] and row['universe']==src['n_universe']
        assert row['target_in_universe']==src['n_target_in_universe']
        assert row['became_hit']==row['ceased_hit']=='0'
    print('All six H3K27ac loss rows agree with uncapped parent overlap flags and archived margins.')

with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR']) as td:
    verify(Path(td))
