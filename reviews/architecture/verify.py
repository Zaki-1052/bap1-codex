# reviews/architecture/verify.py
"""Check archived result identities and reconstruct matched-age ratios by simple arithmetic."""
from common import *
HERE=Path(__file__).resolve().parent
SRC=R/'investigations/architecture'
files=read(SRC/'results/hashes.tsv')
for row in files.itertuples():
    assert (SRC/row.path).stat().st_size==row.bytes and hash_file(SRC/row.path)==row.sha256
print('validated hashes',len(files),flush=True)
rat=read(SRC/'results/development_ratios.tsv')
s=read(SRC/'results/matched_samples.tsv')
results=[]
for marker in ['pc','u10_near','transAB','mc','hmc','total','fraction']:
    d=s[s.match.eq('mid')&s.assay.eq(marker)&s['mode'].eq('value')].sort_values('column')
    assert np.array_equal(d.column,np.arange(len(d)))
    assert len(d)==(12 if marker in ['pc','u10_near','transAB'] else 16)
    x=(d.gain-d.loss).to_numpy().reshape(2,2,-1)
    mu=x.mean(axis=2)
    dev=mu[1]-mu[0]
    inc=mu[:,1]-mu[:,0]
    assert np.isclose(dev[1]-dev[0],inc[1]-inc[0])
    q=rat[rat.assay.eq(marker)&rat.match.eq('mid')]
    np.testing.assert_allclose([dev[0],dev[1],dev[1]/dev[0]],q[['age_c','age_m','ratio']].to_numpy().ravel(),atol=1.e-8)
    results.append(dict(assay=marker,early=inc[0],adult=inc[1],development_ctrl=dev[0],development_mut=dev[1],
                        interaction=dev[1]-dev[0],ratio=dev[1]/dev[0]))
v=pd.DataFrame(results)
print(v.round(5).to_string(index=False))
write(v,HERE/'ratios.tsv')
