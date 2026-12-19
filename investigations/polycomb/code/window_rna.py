# investigations/polycomb/code/window_rna.py
"""Measure aligned adult nuclear RNA fragments in the exact local and paired genomic windows."""
from side_response import *
from age_scores import broader
import subprocess, json, shlex
from datetime import datetime,timezone

DATA=RET/'rna_windows'
CONTACT=R/'investigations/contacts/results'
PREFIX=os.environ.get('CLEAVE_PREFIX','/home/ubuntu/miniconda3/envs/cleave')
TMP=SCRATCH/'rna_windows'
BAM=Path(os.environ.get('RNA_BAM_DIR',str(L/'rnaseq/mouse/aligned')))
LIBS=[f'RNAseqLate{gt}{r}' for gt in ('Ctrl','Mut') for r in range(1,8)]

def regions():
    p=center_window(broader(),4001)
    terms=[p[['landmark',*COLUMNS]].assign(region='local',side='both')]
    sites=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center']]
    assert len(sites)==4437 and sites.landmark.isin(p.landmark).all()
    for region in REGIONS:
        for label in ['left','right']:
            lo,hi=grid.positions(region,label)
            tile=sites.center//1000
            terms.append(sites[['landmark','chrom']].assign(start=(tile+lo)*1000,end=(tile+hi)*1000,region=region,side=label))
    d=pd.concat(terms,ignore_index=True)
    d['id']=d.region+'_'+d.side+'_'+d.landmark
    assert d.id.is_unique and (d.start>0).all() and (d.end<=d.chrom.map(LENGTHS)).all()
    assert clean(d).clean.all() and not overlap_mask(d,bed(GAPS)).any()
    return d

def bam_sources():
    labels=read(CONTACT/'rna_bin_libraries.tsv').set_index('sample').loc[LIBS]
    assert labels.age_days.to_list()[:7]==labels.age_days.to_list()[7:]
    assert labels.sex.to_list()[:7]==labels.sex.to_list()[7:]
    key=read(CONTACT/'rna_bin_sources.tsv')
    key['file']=key.path.map(lambda p:Path(p).name)
    names=[s+'_Aligned.sortedByCoord.out.bam' for s in LIBS]
    seq=key.set_index('file',verify_integrity=True).loc[names]
    for name in names:
        path=BAM/name
        assert path.stat().st_size==seq.loc[name,'bytes']
        with pysam.AlignmentFile(path,'rb') as reads:
            assert reads.has_index() and all(reads.get_reference_length(c)==LENGTHS[c] for c in AUTO)
    return labels,dict(zip(LIBS,[BAM/f for f in names],strict=True)),seq

def count(d):
    TMP.mkdir(exist_ok=True)
    DATA.mkdir(exist_ok=True)
    libs,bams,meta=bam_sources()
    saf=DATA/'regions.saf'
    ann=pd.DataFrame(dict(GeneID=d.id,Chr=d.chrom,Start=d.start+1,End=d.end,Strand='+'))
    write(ann,saf)
    write(libs.reset_index(),TAB/'window_rna_metadata.tsv')
    profiles=[];stats=[]
    for i in range(7):
        names=[LIBS[i],LIBS[i+7]]
        paths=[bams[k] for k in names]
        cmdfile=DATA/f'run{i+1}.json'
        dest=DATA/f'run{i+1}.counts.txt'
        log=DATA/f'run{i+1}.counts.txt.summary'
        print(datetime.now(timezone.utc).isoformat(),i+1,names,flush=True)
        if cmdfile.exists():
            record=json.loads(cmdfile.read_text())
            assert record['inputs']==[meta.loc[p.name,'sha256'] for p in paths]
            assert record['output']==hash_file(dest) and record['summary']==hash_file(log)
            assert record['saf']==hash_file(saf) and record['script']==hash_file(Path(__file__))
        else:
            hashes=[hash_file(p) for p in paths]
            assert hashes==[meta.loc[p.name,'sha256'] for p in paths]
            args=['conda','run','--prefix',PREFIX,'--no-capture-output','featureCounts','-p','--countReadPairs',
                  '-B','-Q','30','-O','-F','SAF','-a',str(saf),'-s','0','--tmpDir',str(TMP),'-T','1','-o',str(dest),*map(str,paths)]
            print(shlex.join(args),flush=True)
            subprocess.run(args,cwd=TMP,check=True)
            record=dict(inputs=hashes,output=hash_file(dest),summary=hash_file(log),saf=hash_file(saf),
                       script=hash_file(Path(__file__)),cmd=shlex.join(args))
            cmdfile.write_text(json.dumps(record,indent=2))
        q=read(dest,comment='#')
        assert q.Geneid.equals(ann.GeneID) and q.Chr.equals(ann.Chr) and q.Start.equals(ann.Start) and q.End.equals(ann.End)
        assert q.Length.equals(ann.End-ann.Start+1)
        assert q.columns[6:].to_list()==list(map(str,paths))
        vals=q.iloc[:,6:]
        qc=read(log).set_index('Status')
        assert qc.columns.to_list()==vals.columns.to_list()
        assert (vals.sum()>qc.loc['Assigned']).all()
        v=vals.copy();v.columns=names
        qc.columns=names
        profiles.append(v);stats.append(qc)
    tab=pd.concat(profiles,axis=1)[LIBS]
    assert tab.notna().all().all() and tab.min().min()>=0
    assert np.equal(tab.to_numpy(),np.floor(tab.to_numpy())).all()
    write(pd.concat([d,tab],axis=1),TAB/'window_rna_counts.tsv.gz')
    write(pd.concat(stats,axis=1)[LIBS].reset_index(),TAB/'window_rna_qc.tsv')
    print('Windows',len(d),'libraries',len(LIBS),flush=True)

def direct():
    d=read(TAB/'window_rna_counts.tsv.gz')
    libs,bams,meta=bam_sources()
    labels=[]
    # Fixed independent checks by chromosome, including the maximum covered window at each scale.
    d['all_counts']=d[LIBS].sum(axis=1)
    for (chrom,region),g in d.groupby(['chrom','region']):
        labels.extend([g.index[len(g)//2],g.all_counts.idxmax()])
    y=d.iloc[sorted(set(labels))]
    counts=[]
    for s,p in bams.items():
        with pysam.AlignmentFile(str(p),'rb') as bam:
            for z in y.itertuples(index=False):
                observed=set()
                for r in bam.fetch(z.chrom,z.start,z.end):
                    if r.is_unmapped or r.mate_is_unmapped:continue
                    assert r.has_tag('NH')
                    if r.get_tag('NH')!=1 or r.mapping_quality<30:continue
                    if not any(a<z.end and b>z.start for a,b in r.get_blocks()):continue
                    observed.add(r.query_name)
                counts.append([s,z.id,z.chrom,z.start,z.end,len(observed),getattr(z,s)])
    checked=pd.DataFrame(counts,columns=['sample','id',*COLUMNS,'pysam','featureCounts'])
    checked['difference']=checked.featureCounts-checked.pysam
    write(checked,TAB/'window_rna_verified.tsv.gz')
    print(checked.difference.value_counts(),flush=True)
    if not checked.difference.eq(0).all():raise ValueError('Inspect differences from direct count.')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['count','validation'])
    args=p.parse_args()
    if args.stage=='count':count(regions())
    else:direct()
