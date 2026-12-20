# reviews/synthesis_gene_check/code/support.py
"""Quantify the effect of the prior BigWig mask on the new integer-count grid."""
from inputs import AUTO, GEN, np, pd, W, read, save

index = read(GEN).set_index("chrom")
records = []
for c in AUTO:
    with np.load(W/"retained/cg"/f"{c}.npz") as f:
        p = f["pos"]
        valid = f["rates"].min(axis=(1,2)) >= 0
    raw = []
    for stage in ["adult","P12"]:
        with np.load(W/"retained/quant"/stage/f"{c}.npz") as f:
            calls=f["raw"]
            raw.append((calls[:,:,2]+calls[:,:,3]).min(1)>0)
    present=raw[0]&raw[1]
    joint=valid&present
    assert joint.sum()==index.loc[c,"dyads"]
    values = dict(chrom=c, reference=len(p), old_only=(valid&~present).sum(),
                  new_only=(present&~valid).sum(), joint=joint.sum())
    print(values)
    records.append(values)
m=pd.DataFrame(records)
save(m,"support.tsv")
print(m.sum())
