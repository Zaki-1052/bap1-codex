# investigations/cell_identity/sorted_chromatin.py
"""Direct GC-enriched reference H3K27ac, unreplicated published tracks at Eomes."""
import pyBigWig
from chromatin import *
files=pd.read_table(HERE.parent/'nuclear/results/external_marks.tsv')
assert len(files)==6 and files.file.is_unique
p=fetch('genes','tss')
atlas=pd.read_table(OUT/'gene_context.tsv.gz')
six=atlas.loc[atlas.det_UBC.ge(350)&atlas.frac_UBC.ge(.45),'gene'].tolist()
targets=['Eomes','Gabra6','Zic1','Dnmt1','Bap1','Hcrtr2']+six
ids=atlas.loc[atlas.gene.isin(targets),'gene_id_unversioned']
p=p.loc[p.ensembl.isin(ids)]
assert p.name.is_unique
print('M10–M25 name changes',set(targets)-set(p.name),set(p.name)-set(targets))
assert len(p)==len(targets)
# Reference each signal to other coding TSS on the same chromosome.
allgenes=fetch('genes','tss')
controls=allgenes.loc[allgenes.clean&allgenes.chrom.eq('chr9')]
rows=[]
for path in files.file:
    with pyBigWig.open(str(W/'downloads/nuclear'/path)) as bw:
        assert bw.chroms('chr9')==124595110
        def measure(row):
            return bw.stats(row.chrom,row.start,row.end,type='mean',exact=True)[0]
        bg=controls.apply(measure,axis=1).to_numpy(float)
        assert np.isfinite(bg).all()
        for _,r in p.iterrows():
            v=measure(r)
            rows.append(dict(file=path,gene=r['name'],chrom=r.chrom,start=r.start,end=r.end,
                             n_chr9=len(bg),value=v,chr9_median=np.median(bg),chr9_percentile=100*(bg<=v).mean()))
a=pd.DataFrame(rows)
print(a.loc[a.gene.eq('Eomes')].to_string(index=False))
save(a,'sorted_promoters.tsv')
