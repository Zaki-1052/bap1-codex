# investigations/polycomb/code/input_agreement.py
"""Check whether two deposited ChIP input series reuse the same underlying track."""
from anchors import *
from itertools import combinations

def check():
    fs=pd.concat([read(TAB/'matlik_tracks.tsv').assign(mark='H3K27me3'),read(TAB/'laas_tracks.tsv')])
    fs=fs[fs.role.eq('input')].set_index('gsm')
    assert fs.index.is_unique and len(fs)==19
    handles={g:np.load(RET/'matlik'/(g+'.npz')) for g in fs.index}
    parts=[];adj=[]
    for chrom in AUTO:
        raw=np.column_stack([f[chrom] for f in handles.values()])
        n=len(raw)//2*2
        x=raw[:n].reshape(-1,2,len(fs))
        bp=np.arange(len(x))*2000
        y=pd.DataFrame(dict(chrom=chrom,start=bp,end=bp+2000))
        good=clean(y).clean&~overlap_mask(y,bed(GAPS))&(y.end<=LENGTHS[chrom])
        parts.append(x[good].reshape(-1,len(fs)))
        adj.append(x[good,0,:]-x[good,1,:])
    for f in handles.values():f.close()
    raw=np.concatenate(parts,axis=0)
    dif=np.concatenate(adj,axis=0)
    # Winsorize only for correlation, allowing for residual extreme repetitive coverage in public tracks.
    def corr(a,absval):
        cut=np.quantile(np.abs(a),.995,axis=0)
        return np.corrcoef(np.clip(a,-cut if absval else 0,cut),rowvar=False)
    c=corr(raw,False)
    f=corr(dif,True)
    rows=[]
    for i,j in combinations(range(len(fs)),2):
        g,h=fs.index[[i,j]]
        rows.append(dict(first=g,second=h,stage1=fs.at[g,'age'],stage2=fs.at[h,'age'],mark1=fs.at[g,'mark'],mark2=fs.at[h,'mark'],
                         n=len(raw),rho_raw=c[i,j],rho_diff=f[i,j],n_exact=(raw[:,i]==raw[:,j]).sum(),
                         n_positive_equal=((raw[:,i]==raw[:,j])&(raw[:,i]>0)).sum()))
    t=pd.DataFrame(rows).sort_values('rho_diff',ascending=False)
    print(t.head(15).round(5).to_string(index=False))
    write(t,TAB/'regional_input_agreement.tsv')

if __name__=='__main__':check()
