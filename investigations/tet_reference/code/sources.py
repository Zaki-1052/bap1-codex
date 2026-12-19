# investigations/tet_reference/code/sources.py
"""Record public reading copies and key internal inputs. Optional fresh downloads."""
from panels import *
import subprocess,sys,platform
from importlib.metadata import version
EL='https://cdn.elifesciences.org/articles/66973/elife-66973-'
GEO='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='
ENA='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA700864&result=read_run&fields='
GH='https://raw.githubusercontent.com/'
urls={
 'methcounts.cpp':GH+'smithlabcode/methpipe/35bd2dfb8e0fabf4c373cc7fd09aa92532c7c66a/src/analysis/methcounts.cpp',
 'merge-methcounts.cpp':GH+'smithlabcode/methpipe/35bd2dfb8e0fabf4c373cc7fd09aa92532c7c66a/src/utils/merge-methcounts.cpp',
 'idat.tar':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE271nnn/GSE271375/suppl/GSE271375_RAW.tar',
 'accession.tsv':ENA+'run_accession,sample_alias,read_count,base_count,fastq_bytes,sra_bytes,experiment_title',
 'fastq.tsv':ENA+'run_accession,sample_alias,fastq_ftp,fastq_md5',
 'paper.xml':GH+'elifesciences/elife-article-xml/master/articles/elife-66973-v1.xml',
 'tet1.csv.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE271nnn/GSE271375/suppl/GSE271375_Tet1_array_betas.csv.gz',
 'manifest.tsv.gz':GH+'zhou-lab/InfiniumAnnotationData/main/Anno/MM285/MM285.mm10.manifest.tsv.gz',
 'mlml.cpp':GH+'smithlabcode/methpipe/35bd2dfb8e0fabf4c373cc7fd09aa92532c7c66a/src/mlml/mlml.cpp',
 'qu.pdf':'https://smithlabresearch.org/papers/Qu_Bioinformatics_2013.pdf',
 'GSE271375_samples.soft':GEO+'GSE271375&targ=gsm&view=full&form=text'
}
for name in ["fig1-figsupp1","fig4-figsupp1","fig4-figsupp2"]:urls[name+".jpg"]=EL+name+"-v1.jpg"
for name in ["oxBS_controls-v1.0.fa","oxBS_controls-v1.0.txt"]:urls[name]=GH+"cegx-ds/cegx_bsExpress/df3ab7977775243ae227cfe7714fdce9469f1f4c/control_reference/"+name
urls["assay_manual.pdf"]="https://photos.labwrench.com/equipmentManuals/25381-8197.pdf"
urls["cegx_local_auto_bsExpress"]=GH+"cegx-ds/cegx_bsexpress_docker/04888f25496d3bc347d8d4d1b1310ba09c795a13/local_auto_bsExpress"
for i in [1,2,3]:urls[f'supp{i}.xlsx']=EL+f'supp{i}-v1.xlsx'
for i in [2,4]:urls[f'fig{i}.jpg']=EL+f'fig{i}-v1.jpg'
for tag in ['ATAC','RNA','OxBS']:
    name=tag+'_processing.R'
    urls[name]=GH+'estoyanova/EStoyanova_eLife_2021/4c2fa6c102e4f868fc91e0dcb0b8c7155b8f8712/'+name
for n in [11229741,4707072]:urls[f'{n}.xml']=f'https://pmc-oa-opendata.s3.amazonaws.com/PMC{n}.1/PMC{n}.1.xml'
for x in ['GSE271375','GSE271376','GSE74402','GPL31950']:urls[x+'.soft']=GEO+x+'&targ=self&view=full&form=text'

def report():
    U.mkdir(exist_ok=True,parents=True)
    rows=[]
    for file,url in urls.items():
        path=U/file
        if '--retrieve' in sys.argv and not path.exists():
            subprocess.run(['curl','-fsSL','--retry','3',url,'-o',str(path)],check=True)
        rows.append(dict(url=url,file=file,bytes=path.stat().st_size,sha256=hash_file(path)))
    write(pd.DataFrame(rows),O/'public_sources.tsv')
    if '--retrieve' in sys.argv:return
    direct=[W/'downloads/geo'/f'GSE166423{n}' for n in ['.soft','_samples.soft','_RAW.tar']]
    direct+=[D/'data/tet_ko_gene_signal.tsv',D/'scripts/preprocess_tet_ko_bigwig.R']
    direct+=[D/'docs/results/section_22_26_tet_dnmt3a_mechanism.md',D/'logs/a4/81_tet_mechanism.txt']
    direct+=[D/'plots/visualizations/tables'/f'tet_ko_comparison_{tag}.tsv' for tag in ['summary','matched_genes']]
    direct+=[one(D/'scripts/viz_sections',f'section_{n}_*.R') for n in [26,61,78,81]]
    direct+=[OUT/f'{s}.tsv.gz' for s in ['genes','atac','islands']]
    direct+=[DEV/'frank_sites.tsv.gz',DEV/'purkinje_files.tsv',DEV/'GSE166423_samples.tsv',R/'manifests/evoc_samples.tsv']
    direct += [I/f'rna/tables/salmon_{age}_adjusted_genes.tsv' for age in ['adult','p12']]
    direct += [I/'perturbation_rna/results/sepp_gene_reference.tsv.gz',I/'long_genes/results/lab100_genes.tsv.gz',I/'nuclear/results/lineage_timing_groups.parquet']
    for r in read(DEV/'purkinje_files.tsv').itertuples():
        assert hash_file(B/r.file)==r.sha256
    print('Existing Purkinje track hashes verified')
    write(pd.DataFrame([dict(path=str(path),bytes=path.stat().st_size,sha256=hash_file(path)) for path in direct]),O/'input_hashes.tsv')
    print('Python',platform.python_version())
    for lib in ['numpy','pandas','scipy','scikit-learn','pysam','pyBigWig','bioframe','pyarrow','matplotlib','openpyxl']:
        print(lib,version(lib))
if __name__=='__main__':report()
