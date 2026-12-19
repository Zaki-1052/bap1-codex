# investigations/tet_reference/code/transfer_genes.py
"""Does strong Bap1 response identify gene sets with differential TKO sensitivity?"""
from genes import *
def split_panels():
    g,d=primary()
    eligible=dict(gene_groups(g))['long_both']
    f,g1=split_values(g)
    p=g[eligible].copy()
    r=p.index
    p['train']=f.loc[r,'baKO_h'];p['test']=g1.loc[r,'baKO_h']
    p['train_pc']=f.loc[r,'pcKO_h'];p['test_pc']=g1.loc[r,'pcKO_h']
    p['gc_base']=f.loc[r,'aC_h']
    p['pc_base']=f.loc[r,'wt_h']
    p['group']=pd.qcut(p.gc56,4,labels=False)*12+pd.qcut(p.pc56,4,labels=False)*3+pd.qcut(p.length,3,labels=False)
    order=p.groupby('group').train.rank(method='first')
    sizes=p.groupby('group').train.transform('size')
    p['tail']=np.select([order<=sizes//4,order>sizes-sizes//4],['strong_loss','weak_loss'],'middle')
    assert np.all(p.groupby(['group','tail']).size().unstack(fill_value=0).eval('strong_loss==weak_loss'))
    return p
if __name__=='__main__':
    p=split_panels()
    cols=['name','chrom','start','end','length','gc56','pc56','train','test','train_pc','test_pc','gc_base','pc_base','group','tail']
    write(p[cols],O/'transfer_genes.tsv.gz')
    print(p.groupby('tail')[cols[4:-2]].mean().to_string())
    print(p['tail'].value_counts())
