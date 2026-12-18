# investigations/architecture/code/windows.py
"""Wider masks, full profile and locus-level validation."""
from omics import *
def run():
    d,f,m=coords()
    mask=AUT&d.cpg.notna().to_numpy()&(d.support.to_numpy()>.90)
    labels=groups(f)
    for k in ['B0','B14','B21','B56','F14','F56','old','S1','S2','S3','S4','S5']:
        d.loc[mask,k]=np.nanmean(m[labels[k]][:,mask],axis=0)*1e6
    q=d.loc[mask].copy()
    assert np.isfinite(q[['B14','B56','F14','F56']]).all().all()
    scores={'color':[],'pc':[]}
    for lib in LIB:
        x=full(np.load(W/(lib+'.npz'))['raw'])
        np.fill_diagonal(x,0)
        y=x[mask][:,np.isfinite(CPG)]
        scores['color'].append(y@(CPG[np.isfinite(CPG)]*1.e6)/y.sum(1))
        scores['pc'].append(q['pc_'+lib].to_numpy())
    q['mature']=q.B56-q.B14
    q['h_age']=q.F56-q.F14
    rows=[]
    for target,x in scores.items():
        x=np.stack(x).T
        for k,v in effects(x).items():q[target+'_'+k]=v
        masks={'full':np.ones(len(q),bool),'half':q.n25.ge(20),'primary':q.valid,
               'complete':q.n25.eq(40)&q.n100.eq(10)}
        for k,mk in masks.items():
            ok=mk&np.isfinite(x).all(axis=1)
            p,_=projections(q.mature[ok].to_numpy(),x[ok],q.chrom[ok].to_numpy(),boot=True)
            rows.append(p.assign(mask=k,score=target))
    write(pd.concat(rows),'masks.tsv')
    cols=['chrom','center','start','end','n25','n100','valid','B0','B14','B21','B56','F14','F56','old','S1','S2','S3','S4','S5','mature','h_age']
    cols+=[k+'_'+j for k in scores for j in CON]
    write(q[cols].reset_index(),'wide_profiles.tsv.gz')
    g=pd.read_csv(RESEARCH/'results/core/genes.tsv.gz',sep='\t')
    v=pd.read_csv(CR/'switch_atlas.tsv',sep='\t')
    genes=['Gabra6','Pmepa1','Bend7','Ntn1','Pkdcc','Clip4','Svil','Adgrl2','Pced1b','Auts2']
    g=g[g.name.isin(genes)&(g.gene_type=='protein_coding')].copy()
    assert g.name.is_unique and len(g)==len(genes)
    examples=[]
    for coord in ('tss','center'):
        x=g[['name','chrom','tss','center']].rename(columns={'center':'gene_center'})
        x['idx']=centered(g,g[coord])
        x=x.join(q[cols[1:]],on='idx').assign(assignment=coord)
        examples.append(x.merge(v[['name','P13_change','adult_change','did','adult','control_age']],on='name',how='left',validate='1:1'))
    res=pd.concat(examples)
    print(res[['name','assignment','valid','mature','h_age','pc_controlAge','pc_P13','pc_adult','color_adult']].to_string(index=False))
    write(res,'wide_examples.tsv')
    s=pd.read_excel(D/'NIHMS1985639-supplement-Table_S2.xlsx',header=1)
    print(s.columns)
    write(s[s['experiment name'].str.startswith('dipc-mouse-cerebellum',na=False)],'animals.tsv')
    bd=pd.read_excel(D/'NIHMS1985639-supplement-Table_S6.xlsx',sheet_name='mouse')
    print(bd.shape,bd.columns.to_list(),bd.iloc[0].to_dict())
    bd.to_parquet(W/'s6.parquet',index=False)
if __name__=='__main__':run()
