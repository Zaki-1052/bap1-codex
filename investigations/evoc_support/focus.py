# investigations/evoc_support/focus.py
"""Verify selected losses independently in original Tabix exports, and quantify alternatives."""
from support_ledger import *
import pysam
FOCUS=['Auts2','Rims1','Nrxn2','Fhad1','Kazn','Pum1','Slc13a1','Eomes','Mctp1','Lsamp','Zbtb20','Syt1']
LOC={'P12':P/'bigwig/quant_CG','adult':P/'quant_CG_adult'}
SOURCES=[one(LOC['P12'],'*.json'),R/'manifests/adult_quant_command.json',A/'diagnostics/params.json',
         A.parent/'evoc_run.sb',A.parent/'biomodal_docs.md']
INVALID=['GRCm38p6','GRCm39']
SETS=['gene','patch','upstream_peak','left','right']


def loci():
    x=read(OUT/'genes.tsv.gz')
    x=x[x.name.isin(FOCUS)].copy()
    assert set(x.name)==set(FOCUS) and x.name.is_unique
    table=read(TAB/'patch_placements.tsv').query("category=='fix'")
    sites=read(R/'investigations/polycomb/results/paper_site_candidates.tsv').query("locus=='Rims1' and candidate")
    assert sites.chrom.eq('chr1').all()
    targets=[x[COLUMNS+['name','ensembl']].assign(section='gene',source='GENCODE')]
    for r in x.itertuples():
        linked=table[(table.chrom==r.chrom)&(table.end>r.start)&(table.start<r.end)].copy()
        for patch in linked.itertuples():
            for loc,i,j in [('patch',patch.start,patch.end),('left',patch.start-50000,patch.start),
                            ('right',patch.end,patch.end+50000)]:
                targets.append(pd.DataFrame([dict(chrom=r.chrom,start=i,end=j,name=r.name,ensembl=r.ensembl,
                                                 section=loc,source=patch.alt)]))
    z=sites[COLUMNS+['landmark']].rename(columns={'landmark':'source'})
    targets.append(z.assign(name='Rims1',ensembl=x.loc[x.name=='Rims1','ensembl'].item(),section='upstream_peak'))
    w=pd.concat(targets,ignore_index=True)
    w['key']=np.arange(len(w))
    assert np.all(w.end>w.start) and w.start.min()>0
    return w


def records():
    rows=[]
    for k,f in zip(['P12','adult'],SOURCES):
        m=json.loads(f.read_text())
        cmd=m['command']
        assert 'evoC_Bap1_run.genome.GRCm38_primary_assembly.dedup.CG.zarrz' in cmd
        assert '--skip-rows-zero-counts' in cmd and '--tabix' in cmd and 'export quant' in cmd
        rows.append(dict(source=k,field='command',value=cmd,file=str(f),sha256=hash_file(f)))
    m=json.loads(SOURCES[2].read_text())
    for field in ['ref_genome','bwa_mem2_ref','genome_fasta','reference_path','blacklist']:
        rows.append(dict(source='adult_1.5',field=field,value=m[field],file=str(SOURCES[2]),sha256=hash_file(SOURCES[2])))
    assert m['ref_genome']=='GRCm38'
    for f in SOURCES[3:]:
        rows.append(dict(source='archive',field='contents',value='See upstream source',file=str(f),sha256=hash_file(f)))
    write(pd.DataFrame(rows),TAB/'reference_evidence.tsv')


def audit(x):
    qc=[]
    for sample in tiles.BIO.itertuples():
        f=LOC[sample.stage]/f'{sample.sample_id}.genome.modc_quant.tsv.gz'
        with pysam.TabixFile(str(f)) as tbx:
            assert tbx.header[0].strip()=='# Chrom Start num_modC num_mC num_hmC num_C num_total strand'
            for r in x.itertuples():
                name=r.chrom[3:]
                vals=[]
                for line in tbx.fetch(name,r.start,r.end):
                    b=line.split('\t')
                    assert b[0]==name and b[7]=='.' and r.start<=int(b[1])-1<r.end
                    vals.append(list(map(int,b[1:7])))
                a=np.asarray(vals,dtype='i8').reshape(-1,6)
                loc=a[:,0]-1
                den=a[:,1]+a[:,4]
                assert np.all(np.diff(loc)>0) and np.all(den<=a[:,5])
                qc.append(dict(key=r.key,stage=sample.stage,sample_id=sample.sample_id,genotype=sample.condition,
                       sex=sample.sex,rows=len(a),callable=(den>0).sum(),calls=den.sum(),mod=a[:,1].sum(),
                       mc=a[:,2].sum(),hmc=a[:,3].sum(),num_total=a[:,5].sum(),depth3=(den>=3).sum(),
                       max_depth=den.max(initial=0)))
    d=pd.DataFrame(qc)
    assert d.groupby('key').size().eq(16).all()
    write(d,TAB/'tabix.tsv')
    return d


def pilot(x):
    agg=[];detail=[]
    for c,p in x.groupby('chrom'):
        with np.load(TARGET/(c+'.npz')) as z:
            assert z['samples'].tolist()==SAMPLES
            pos=z['pos']
            matrix=z['counts'].astype('i8')
        for r in p.itertuples():
            a,b=pos.searchsorted([r.start,r.end])
            m=matrix[a:b,:,0];depth=matrix[a:b].sum(2)
            coverage=depth.sum(0)
            h=(depth>0).all(1)
            agg.append(dict(key=r.key,nref=b-a,ever_WGBS=(depth.max(1)>0).sum(),all_WGBS=h.sum(),pilot_total=depth.sum()))
            for j,s in enumerate(SAMPLES):
                measured=depth[:,j]>0
                def rate(eligible):
                    return 100*np.mean(m[eligible,j]/depth[eligible,j]) if eligible.any() else np.nan
                detail.append(dict(key=r.key,sample=s,n=measured.sum(),calls=coverage[j],m=m[:,j].sum(),
                                   own=rate(measured),shared_n=h.sum(),shared=rate(h)))
    write(pd.DataFrame(detail),TAB/'pilot.tsv')
    return pd.DataFrame(agg)


def main():
    records()
    x=loci()
    z=pilot(x)
    d=audit(x)
    out=x.merge(z,on='key',validate='1:1')
    for st in LOC:
        r=d[d.stage==st].groupby('key').agg(calls=('calls','sum'),max_depth=('max_depth','max'),max_rows=('rows','max'),
            num_total=('num_total','sum'),depth3=('depth3','sum')).add_prefix(st+'_')
        out=out.join(r,on='key',validate='1:1')
        v=read(R/f'investigations/spatial/legacy/{st}_genes.tsv.gz')
        intervals=set(zip(v.chrom,v.start,v.end,v.name))
        out[st+'_in_table']=[(r.chrom,r.start,r.end-1,r.name) in intervals if r.section=='gene' else None
                             for r in out.itertuples()]
    write(out,TAB/'focus.tsv')
    print(out.query("section in ['gene','upstream_peak']")[['name','source','nref','P12_calls','P12_max_depth',
          'adult_calls','adult_max_depth','ever_WGBS','all_WGBS','P12_in_table','adult_in_table']].to_string(index=False))


if __name__=='__main__':main()
