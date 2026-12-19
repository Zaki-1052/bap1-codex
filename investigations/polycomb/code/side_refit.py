# investigations/polycomb/code/side_refit.py
"""Challenge same-site orientation with independent baseline controls, full coding genes and disjoint loci."""
from side_response import *

def nonintersect(d):
    chosen=np.zeros(len(d),bool)
    for c,ii in d.groupby('chrom').indices.items():
        z=d.iloc[ii].sort_values(['ac_c','center'],ascending=[False,True])
        mask=np.zeros((LENGTHS[c]+999)//1000,dtype=bool)
        for i in z.index:
            m=int(d.center[i]//1000)
            if mask[m]:continue
            chosen[i]=True
            mask[max(m-100,0):m+101]=True
        q=np.sort(d.loc[ii[chosen[ii]],'center'].to_numpy()//1000)
        assert (np.diff(q)>=101).all()
    return chosen

def gene_orientation(d,r):
    # Require full coverage by exactly one coding gene and no other protein-coding gene in the interval.
    p=d[['landmark','chrom','center']].copy()
    tile=d.center//1000
    width=grid.MAP[r][1]
    p['start']=(tile-width)*1000;p['end']=(tile+width+1)*1000
    g=read(OUT/'genes.tsv.gz')
    i,j=find_overlaps(p,g).T
    inside=(p.start.to_numpy()[i]>=g.start.to_numpy()[j])&(p.end.to_numpy()[i]<=g.end.to_numpy()[j])
    single=np.bincount(i,minlength=len(p))[i]==1
    good=inside&single
    ans=np.zeros(len(p),int)
    ans[i[good]]=np.where(g.strand.to_numpy()[j[good]]=='+',1,-1)
    return ans

def scenarios(d,k36):
    broad=nonintersect(d)
    new=~d.relative_new.to_numpy()
    # Carry out the split anew, as the rank thresholds depend on membership.
    choices=[('complete',np.ones(len(d),bool),[]),('nonoverlap',broad,[]),('no_new',new,[]),
         ('drop_top',d.me3_d.lt(d.me3_d.quantile(.95)).to_numpy(),[]),
         ('held',d.held.to_numpy(),[]),
         ('baseline_A',np.ones(len(d),bool),['me3_c_A']),
         ('baseline_B',np.ones(len(d),bool),['me3_c_B']),
         ('normal',np.ones(len(d),bool),['P7','P21','P7_ac','P21_ac','P21_k36'])]
    outputs=[];audit=[]
    for r in REGIONS:
        orient=gene_orientation(d,r)
        d[r+'_side_gene_dir']=orient
        same=[('within_gene',orient!=0,['gene_dir'])]
        for scope,mask,extra in choices+same:
            sub=d.loc[mask]
            print(r,scope,len(sub),'of',len(d),flush=True)
            w,q=assign(sub,r,'k36me2',split_di(k36[r][mask]),'local',.25,extra=extra)
            audit.extend([{**z,'scope':scope} for z in q])
            if w is None:continue
            outputs.append(pd.DataFrame(dict(scope=scope,driver='k36me2',region=r,model='local',frac=.25,
                   landmark=sub.landmark,left=w[:,0],right=w[:,1])))
    return pd.concat(outputs,ignore_index=True),pd.DataFrame(audit)

def run():
    x=matched('primary')
    d,raw,k36=prepare(x)
    w,r=scenarios(d,k36)
    ref=read(TAB/'side_weights.tsv.gz').query("driver=='k36me2' and model=='local' and frac==.25")
    ix=['region','landmark'];cols=['left','right']
    v=w.query("scope=='complete'").set_index(ix)
    q=ref.set_index(ix).loc[v.index]
    np.testing.assert_allclose(v[cols],q[cols],atol=1e-10)
    print('Complete-site comparison replicated')
    tab=r.groupby(['scope','region']).agg(n=('n_sites','first'),n_eligible=('used','first'),fits=('supported','sum'),
                 mean_chosen=('score','mean'),held_contrast=('holdout','mean'),max_smd=('max_abs_smd','max'),
                 ess_right=('ess_right','mean'),ess_left=('ess_left','mean')).reset_index()
    print(tab.round(3).to_string(index=False))
    write(w,TAB/'side_refit_weights.tsv.gz')
    write(r,TAB/'side_refit_support.tsv.gz')
    write(tab,TAB/'side_refit_groups.tsv')
    write(d[['landmark','chrom','center','held']+[k+'_side_gene_dir' for k in REGIONS]],TAB/'side_refit_positions.tsv.gz')
if __name__=='__main__':run()
