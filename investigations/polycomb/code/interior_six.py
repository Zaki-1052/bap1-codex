# investigations/polycomb/code/interior_six.py
"""Rebuild H3K36me2 interior-bin means with the sixth pair and compare the original ten tracks."""
from anchors import *
from measure import BASE

def run():
    genes=coordinates('genes')
    w=center_window(read(OUT/'ub.tsv.gz').query('valid_summit'),4001)
    tr=[f'adult_k36me2_{gt}_main_{j}' for gt in ('ctrl','mut') for j in range(1,7)]
    records=[]
    for chrom in AUTO:
        g=genes[genes.chrom==chrom].reset_index(drop=True)
        tiles=pd.read_parquet(BASE/'tiles'/f'{chrom}.parquet',columns=[*COLUMNS,*tr],use_threads=False)
        usable=clean(tiles).clean&~overlap_mask(tiles,bed(GAPS))&~overlap_mask(tiles,w)
        indices=tiles[usable].reset_index(drop=True)
        i,j=find_overlaps(indices,g).T
        single=np.bincount(i,minlength=len(indices))[i]==1
        inside=(indices.start.to_numpy()[i]>=g.start.to_numpy()[j]+2000)&(indices.end.to_numpy()[i]<=g.end.to_numpy()[j]-2000)
        keep=single&inside
        selected=indices.iloc[i[keep]][tr].astype(float)
        selected['ensembl']=g.ensembl.to_numpy()[j[keep]]
        grouped=selected.groupby('ensembl',sort=False)
        values=grouped.mean(numeric_only=True)
        values['tiles']=grouped.size()
        records.append(values)
        print(chrom,len(values),len(selected),flush=True)
    a=pd.concat(records)
    b=pd.read_parquet(RET/'interior.parquet',use_threads=False).query("definition=='disjoint'").set_index('ensembl')
    assert a.index.is_unique and b.index.is_unique and set(a.index)==set(b.index)
    z=a.loc[b.index]
    assert (z.tiles==b.tiles).all()
    orig=[k for k in tr if k in b]
    assert len(orig)==10
    np.testing.assert_allclose(z[orig],b[orig],atol=1.e-6,rtol=1.e-5)
    write(z.reset_index(),TAB/'gene_interiors_k36.tsv.gz',float_format='%.9g')
    print('Reproduced previous 10 sample values on',len(z),'genes')
if __name__=='__main__':run()
