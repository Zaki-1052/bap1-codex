# investigations/cell_identity/verify.py
"""Check exported values independently against retained inputs and other implementations."""
import platform, sys, re, hashlib, importlib.metadata as meta
from reference import *
from scipy.stats import linregress

print(platform.platform(),sys.version)
for p in ['pandas','numpy','scipy','h5py','matplotlib','pyBigWig','pysam','pyarrow']:
    print(p,meta.version(p))
for doc in HERE.glob('*.md'):
    for link in re.findall(r'\]\(([^)]+)\)',doc.read_text()):
        if link.startswith('http'):continue
        assert (HERE/link).exists(),(doc,link)
q=pd.read_table(OUT/'adult_junctions.tsv')
a=q[q.transcripts.notna()]
assert len(a)==84 and (a.n_frag==a.star_unique).all()
c=pd.read_table(OUT/'codetection.tsv')
assert c.eomes.sum()==15579
d=pd.read_table(OUT/'sepp_umi.tsv.gz').query("symbol=='Eomes'")
u=pd.read_table(OUT/'sepp_groups.tsv',keep_default_na=False)
z=pd.read_table(OUT/'sepp_focus.tsv').query("symbol=='Eomes'").set_index('stage')
for age,m in u.groupby('stage'):
    assert int(d[m['sample']].sum(axis=1).item())==z.loc[age,'total']
s=pd.read_table(OUT/'scores.tsv.gz')
f=pd.read_table(OUT/'effects.tsv')
for (age,panel),m in s.groupby(['stage','panel']):
    for adjust in [False,True]:
        g=f.query('stage==@age and panel==@panel and adjust==@adjust')
        r=m.condition.eq('mut').astype(float)
        if adjust and age=='p12':
            x=np.column_stack((np.ones(len(r)),m.sex.eq('female'),m.age_days.eq(12)))
            r=r-x@np.linalg.lstsq(x,r,rcond=None)[0]
        elif adjust:
            r=r-r.groupby(m.stratum).transform('mean')
        val=linregress(r,m.score).slope
        assert np.isclose(val,g.delta.item(),atol=1e-7)
print('Validated',len(f),'animal-level panel effects by regression on residualized genotype')
for p in ['identity','locus','tracks']:
    for ext in ['pdf','png']:
        file=HERE/'figures'/(p+'.'+ext)
        assert file.stat().st_size>10000,file
print('Checks passed')
