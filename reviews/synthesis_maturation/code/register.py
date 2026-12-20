# reviews/synthesis_maturation/code/register.py
"""Identity of inputs, retained products and local checks of exposure balance."""
from model import *
from pathlib import Path
def main():
    files=[D/f for f in ['panel.parquet','weights.parquet','support.parquet','em_counts.tsv','effects.tsv.gz']+[f'dna_{z}.parquet' for z in BANDS]]
    files.extend([A/'tiles.tsv',A/'libraries.tsv',A/'TAB_sources.tsv',C/'reference_manifest.tsv',C/'reference_counts.tsv',
                  C/'reference_provenance.tsv',PUB/'mapped_files.tsv',R/'verification/regions/assignments.tsv',
                  R/'investigations/direction/results/files_WGBS.tsv',R/'investigations/masking/results/rematch_ub_6_windows.parquet',
                  W/'atlas/dyads/coordinates.npz'])
    manifest=[]
    for f in [*files,*sorted(KEEP.glob('*'))]:
        manifest.append(dict(kind='intermediate' if KEEP in f.parents else 'input',file=str(f),size=f.stat().st_size,sha256=check(f)))
    write(manifest,'manifest.tsv')
    prior=par(R/'investigations/masking/results/rematch_ub_6_windows.parquet')
    d=prior[prior.scenario.eq('read_only')].copy()
    d['assignment']='w'+d.early.astype(str)+d.adult.astype(str)+d.test_sex
    r=par(KEEP/'verification.parquet')
    sub=r[r.source=='he'].groupby('row').size()
    x=par(D/'panel.parquet')
    k=d.merge(x.loc[x.row.isin(sub[sub==3].index),['row','chrom','start']],on=['chrom','start'],validate='many_to_one')
    expected=read(OUT/'extended_levels.tsv').query("band=='core'").set_index(['arm','assignment'])
    rows=[]
    for (arm,sc),g in k.groupby(['arm','assignment']):
        n=len(g)
        assert n==expected.at[(arm,sc),'n']
        np.testing.assert_allclose(g.weight.sum(),expected.at[(arm,sc),'raw_mass'])
        est=lambda col:np.average(g[col],weights=g.weight)
        rows.append(dict(arm=arm,assignment=sc,n=n,mass=g.weight.sum(),ess=g.weight.sum()**2/np.sum(g.weight**2),
                         ub=est('lab_logFC'),control_ub=est('lab_logc'),attained=est('total_adult'),atac=est('atac_d')))
    print(write(rows,'extended_ub.tsv').groupby('arm').mean(numeric_only=True).round(4).to_string())
    print('versions',len(manifest),sum(t['size'] for t in manifest if t['kind']=='intermediate'))
if __name__=='__main__': main()
