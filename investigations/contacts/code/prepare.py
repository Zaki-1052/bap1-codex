# investigations/contacts/code/prepare.py
"""Use gene and candidate-element measurements *before* ABC thresholding."""
from common import *
import bioframe as bf
import gzip, re

def neighborhood_file(geno,kind):
    return ABC / 'repo/results' / f'{geno}_cerebellum' / 'Neighborhoods'/f'{kind}List.txt'

def neighborhoods(kind):
    key=['chr','start','end']
    key += (['name','strand','tss','Ensembl_ID','gene_type'] if kind=='Gene' else ['class'])
    grouped={}
    for geno in ['WT','KO']:
        fn=neighborhood_file(geno,kind)
        header=pd.read_csv(fn,sep='\t',nrows=0).columns
        covariates=['ATAC.RPM','H3K27ac.RPM']
        samples=[c for c in header if c.startswith('H3K27ac.sorted_') and c.endswith('.RPM')]
        expected='Ctrl' if geno=='WT' else 'Mut'
        assert len(samples)==5
        assert all(f'{expected}{i+1}_' in c for i,c in enumerate(samples))
        names={**dict(zip(covariates,['atac','ac'])),**{c:f'ac{i+1}' for i,c in enumerate(samples)}}
        if kind=='Gene':
            names.update({f'{c}.TSS1Kb':'tss_'+k for c,k in names.items()})
            names.update({'PromoterActivityQuantile':'quant','Expression':'expression'})
        else:
            names.update({'activity_base':'act','activity_base_no_qnorm':'noq'})
        tbl=pd.read_csv(fn,sep='\t',usecols=key+list(names)).rename(columns=names)
        for prefix in (['','tss_'] if kind=='Gene' else ['']):
            s=tbl[[f'{prefix}ac{i}' for i in range(1,6)]].mean(axis=1)
            np.testing.assert_allclose(s,tbl[prefix+'ac'],atol=1.1e-6,rtol=1.e-6)
        if kind=='Gene':
            assert tbl.expression.isna().all()
            tbl=tbl.drop(columns='expression')
            assert not tbl.name.duplicated().any()
            assert not tbl.Ensembl_ID.duplicated().any()
            assert tbl.tss.eq(np.where(tbl.strand.eq('+'),tbl.start,tbl.end)).all()
        else:
            expected=np.sqrt(tbl.ac*tbl.atac)
            print(geno,kind,'largest activity formula mismatch using six decimal RPM', np.abs(expected-tbl.act).max())
            np.testing.assert_allclose(expected,tbl.act,atol=.00005,rtol=1e-4)
            np.testing.assert_allclose(tbl.act,tbl.noq)
            tbl=tbl.drop(columns='noq')
            assert not tbl[['chr','start','end']].duplicated().any()
        assert not tbl.isna().any().any()
        grouped[geno]=tbl
    d=grouped['WT'].merge(grouped['KO'],on=key,validate='one_to_one',suffixes=['_wt','_ko'],how='outer',indicator=True)
    assert d._merge.eq('both').all()
    return d.drop(columns='_merge').rename(columns={'chr':'chrom'})

def transcript_starts():
    """All annotated TSSs. For sensitivity, include alternative and noncoding transcripts."""
    rows=[];allgenes=[]
    idp=re.compile('gene_id "([^".]+)\\.')
    namep=re.compile('gene_name "([^"]+)"')
    with gzip.open(ABC/'reference/gencode.vM25.annotation.gtf.gz','rt') as f:
        for line in f:
            if line.startswith('#'): continue
            c,_,typ,a,b,_,strand,_,meta=line.rstrip().split('\t')
            if c not in AUTOS: continue
            if typ=='transcript':
                tss=int(a)-1 if strand=='+' else int(b)
                rows.append([c,tss-2000,tss+2000])
            elif typ=='gene':
                allgenes.append([idp.search(meta).group(1),namep.search(meta).group(1),c,int(a)-1,int(b),strand])
    return (bf.merge(pd.DataFrame(rows,columns=['chrom','start','end'])),
            pd.DataFrame(allgenes,columns=['Ensembl_ID','symbol','chrom','start','end','strand']))

def rna(age):
    d=pd.read_excel(RNA[age],sheet_name='Output')
    print(age,'RNA rows',len(d),'duplicate symbols',d.ensembl_gene_id.duplicated().sum())
    assert d.ensembl_gene_id.notna().all() and d.ensembl_gene_id.is_unique
    ctrl=[c for c in d if 'ctrl' in c]
    mut=[c for c in d if 'mut' in c]
    assert len(ctrl)==len(mut)==(7 if age=='adult' else 5)
    d['lib_delta']=np.log2((d[mut].mean(axis=1)+1)/(d[ctrl].mean(axis=1)+1))
    print('Correlation of workbook fold with normalized library mean contrast', d.lib_delta.corr(d.log2FoldChange))
    assert d.lib_delta.corr(d.log2FoldChange)>.9
    d=d.rename(columns={'ensembl_gene_id':'name','baseMean':'mean','log2FoldChange':'lfc','lfcSE':'se'})
    d=d.rename(columns={c:f'{age}_{c}' for c in d if c!='name'})
    return d

def main():
    info()
    inputs=[neighborhood_file(g,k) for g in ['WT','KO'] for k in ['Gene','Enhancer']]
    inputs+=[RNA[a] for a in AGES]+[ABC/'reference/gencode.vM25.annotation.gtf.gz',ABC/'reference/mm10_genes.bed']
    inputs+=[TADS/f for f in ['cre_artifact_blacklist.bed','250123blacklist.bed','mm10-blacklist.v2.bed']]
    inputs+=[ABC/'repo/config/config-biosamples-mm10.tsv',ABC/'repo/config/config.yaml',
             ABC/'scripts/step0a_gene_annotations.sb',MAR/'peaks/atac_seq/generate_consensus.sh']
    inputs+=[ABC/'ABC-Enhancer-Gene-Prediction/workflow/scripts'/f for f in [
        'tools.py','neighborhoods.py','predict.py','predictor.py','hic.py']]
    inputs+=[ABC/'repo/results'/f'{g}_cerebellum'/f for g in ['WT','KO'] for f in [
        'Peaks/params.txt','Predictions/parameters.predict.txt','Peaks/macs2_peaks.narrowPeak']]
    attack=MAR/'peaks/atac_seq/consensus_all.bed'
    inputs+=[attack]
    for geno in ['WT','KO']:
        assert read_bed(attack).equals(read_bed(ABC/'repo/results'/f'{geno}_cerebellum'/'Peaks/macs2_peaks.narrowPeak'))
    g=neighborhoods('Gene')
    e=neighborhoods('Enhancer')
    print('ABC',len(g),'genes',len(e),'candidate elements', e['class'].value_counts().to_dict())
    transcripts,gencode=transcript_starts()
    cols=['Ensembl_ID','chrom','start','end','strand']
    g=g.merge(gencode,on=cols,how='left',validate='one_to_one')
    g['unambiguous']=g.name.eq(g.symbol)&~g.symbol.isin(gencode.symbol[gencode.symbol.duplicated(False)])
    print('gene names missing or differing from GENCODE on autosomes',g.loc[g.chrom.isin(AUTOS)&~g.name.eq(g.symbol),['name','symbol']].head(20))
    print('autosomal unambiguous',g.unambiguous.sum(),'of',g.chrom.isin(AUTOS).sum())
    g['tss_clean']=clear(g.assign(start=g.tss-7500,end=g.tss+7500))
    g['gene_clean']=clear(g)
    g['cre_free']=clear(g,read_bed(TADS/'cre_artifact_blacklist.bed'))
    g['length']=g.end-g.start
    g['tbin']=g.tss//RES
    e['mid']=(e.start+e.end)//2
    e['ebin']=e.mid//RES
    e['clean']=clear(e)
    e['away_tss']=clear(e,transcripts)
    for age in AGES:
        x=rna(age)
        g=g.merge(x,on='name',how='left',validate='one_to_one')
        print(age,'RNA matched by symbol',g[age+'_lfc'].notna().sum())
        x.to_parquet(CACHE/f'rna_{age}.parquet',index=False)
    q=g.copy()
    steps=[]
    for label,test in [
        ('shared ABC genes',lambda d: d.notna().any(axis=1)),
        ('has adult RNA',lambda d: d.adult_lfc.notna()),
        ('protein coding',lambda d: d.gene_type.eq('protein_coding')),
        ('autosomal',lambda d: d.chrom.isin(AUTOS)),
        ('unique symbol and GENCODE locus',lambda d: d.unambiguous),
        ('TSS +/- 7.5 kb clean and gene avoids Cre',lambda d: d.tss_clean&d.cre_free),
        ('adult baseMean >= 20',lambda d: d.adult_mean>=20)]:
        q=q.loc[test(q)]
        steps.append({'step':label,'n':len(q)})
    print(pd.DataFrame(steps).to_string(index=False))
    g['primary']=g.name.isin(q.name)
    print('Genes sharing primary TSS bins',q[['chrom','tbin']].duplicated(keep=False).sum())
    print('Elements off annotated TSS +/- 2kb, clean',pd.crosstab(e['class'],e.clean&e.away_tss))
    tsv(pd.DataFrame(steps),'gene_flow.tsv')
    tsv(g.loc[g.primary,['chrom','start','end','strand','name','Ensembl_ID','tss','gene_clean','adult_mean',
                         'adult_lfc','adult_se','adult_padj','P13_mean','P13_lfc','P13_se','P13_padj']],
        'promoter_cohort.tsv.gz')
    g.to_parquet(CACHE/'genes.parquet',index=False)
    e.to_parquet(CACHE/'elements.parquet',index=False)
    transcripts.to_parquet(CACHE/'transcript_windows.parquet',index=False)
    file_index(inputs,'gene_element_files.tsv')

if __name__=='__main__': main()
