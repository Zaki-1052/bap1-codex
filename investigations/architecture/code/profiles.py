# investigations/architecture/code/profiles.py
"""Independent chronological contrasts and method comparisons at one megabase."""
from common import *
import warnings
from scipy.stats import rankdata
from scipy.ndimage import uniform_filter1d

def centered(d,start):
    assert d.chrom.isin(AUTOS).all()
    return np.array([IX[c,int((p+500000)//SIZE)*SIZE] for c,p in zip(d.chrom,start)])

def coords():
    d=BINS.copy()
    pc=pd.read_parquet(WORK/'retained/contacts/pc1_bins.parquet',use_threads=False)
    pc=pc.loc[pc.clean].copy()
    pc['idx']=centered(pc,pc.start)
    agg=pc.groupby('idx')
    d['n25']=agg.size()
    d['ncpg_proxy']=d.cpg*1e6
    for lib in LIB:
        d['pc_'+lib]=agg[lib].mean()
    t=pd.read_parquet(WORK/'retained/contacts/trans/replicates.parquet',use_threads=False)
    assert not t[['chrom','b100']].duplicated().any()
    t['idx']=centered(t,t.b100*100000)
    tg=t.groupby('idx')
    d['n100']=tg.size()
    for lib in LIB:d['transAB_'+lib]=tg[lib+'_balanced_AoverB'].mean()
    f=read('cells.tsv.gz').set_index('id')
    z=np.load(W/'published.npz')
    assert (z['ids']==f.index).all()
    mat=z['colors']
    d['support']=np.isfinite(mat).mean(axis=0)
    d['valid']=AUT & d.n25.ge(32)&d.n100.ge(8)&d.support.ge(.90)&d.cpg.notna()
    print('mask n',d.valid.sum(),d[d.valid].groupby('chrom').size().min())
    assert d.valid.sum()>1500
    return d,f,mat

def groups(f):
    groups=dict(f.groupby('pool').indices)
    for label,g in f[f.gc].groupby('type'):
        groups[label]=f.index.get_indexer(g.index)
    for label,g in f[f.gc].groupby(f.cohort+f.age.astype(int).astype(str)):
        groups[label]=f.index.get_indexer(g.index)
    for label,g in f[f.gc&f.cohort.eq('B')&f.age.eq(14)].groupby('type'):
        groups['B14'+label]=f.index.get_indexer(g.index)
    # Different genetic backgrounds provide independent comparators.
    groups['D']=np.flatnonzero((f.cohort=='D')&f.gc)
    groups['old']=np.flatnonzero((f.cohort=='B')&(f.age>=365)&f.gc)
    return groups
def reference():
    d,f,m=coords()
    use=d.valid.to_numpy()
    labels=groups(f)
    mat=m[:,use]*1.e6
    print(pd.Series(np.isfinite(mat).mean(axis=1)).describe())
    z=(mat-np.nanmean(mat,axis=1)[:,None])/np.nanstd(mat,axis=1)[:,None]
    out={}
    n=[]
    for label,idx in labels.items():
        if len(idx)<5: continue
        n.append([label,len(idx),f.iloc[idx].ultra.mean(),f.iloc[idx].ultra.std(),f.iloc[idx].pairs.median()])
        for k,val in [('raw',mat),('z',z)]:
            with warnings.catch_warnings():
                warnings.filterwarnings('ignore','Mean of empty slice')
                out[k+'_'+label]=np.nanmean(val[idx],axis=0)
    ref=pd.DataFrame(out,index=d.index[use])
    d=d.join(ref)
    write(d.reset_index(names='idx'),'reference.tsv.gz')
    write(pd.DataFrame(n,columns=['label','cells','mean_ultra','sd_ultra','median_contacts']),'cohorts.tsv')
    print(pd.Series({k:len(x) for k,x in labels.items()}))
    assert np.isfinite(ref[['raw_B14','raw_B56','raw_F14','raw_F56','raw_S1','raw_S5']]).all().all()

def axes(d,kind='raw'):
    def g(label):return d[kind+'_'+label].to_numpy()
    columns={'mature':('B56','B14'),'neonatal':('B14','B0'),'pre14':('B14','B7'),
             'early':('B21','B14'),'middle':('B28','B21'),'late':('B56','B21'),
             'post28':('B56','B28'),'aged':('old','B56'),'oldest':('B637','B385'),
             'life':('old','B0'),'h_age':('F56','F14'),'v_age':('V56','F14'),
             'diverse_age':('D','B14'),'lowXA':('B56L','B14L'),'highXA':('B56H','B14H'),
             'same_day':('B14S3','B14S1'),'stage':('S4','S2'),'st_life':('S5','S1'),
             'post56':('B175','B56'),'later':('B175','B28')}
    a={k:g(i)-g(j) for k,(i,j) in columns.items()}
    for i in range(1,5):a[f's{i}']=g(f'S{i+1}')-g(f'S{i}')
    for j in ('Ast','MLI','Olig','PC2','Mic','OPC'):
        a[j]=g(j+'m')-g('B56')
    return pd.DataFrame(a,index=d.index)

def full(packed):
    h=np.zeros((N,N),dtype=float)
    h[np.tril_indices(N)]=packed
    return h+h.T-np.diag(np.diag(h))

def matrix_scores(x,valid):
    # Merged counts convert directly to a conditional contact-weighted mean.
    np.fill_diagonal(x,0.)
    rows=x[valid]
    cpg=CPG*1.e6
    def mean(mat,s):
        den=mat.sum(axis=1)
        return np.divide(mat@s,den,out=np.full(len(mat),np.nan),where=den>0)
    finite=np.isfinite(cpg)
    d={'color':mean(rows[:,finite],cpg[finite]),'auto':mean(rows[:,finite&AUT],cpg[finite&AUT])}
    h=rows[:,valid]
    arr=BINS.loc[valid,'chrom'].to_numpy()
    codes=pd.factorize(arr)[0]
    dist=np.abs(np.subtract.outer(BINS.loc[valid,'center'].to_numpy(),BINS.loc[valid,'center'].to_numpy()))//SIZE
    tr=codes[:,None]!=codes[None,:]
    dist[tr]=255
    masks={'all':dist>0,'near':(dist>0)&(dist<10),'ultra':(dist>=10)&(~tr),'trans':tr,'far':dist>=10,'cis':(~tr)&(dist>0)}
    amounts={}
    for name,mask in masks.items():
        y=h*mask
        d[name]=mean(y,cpg[valid])
        amounts[name]=y.sum(axis=1)
    for name in ['near','ultra','trans']:
        d['w_'+name]=amounts[name]/amounts['all']
    return d

def lab():
    d=read('reference.tsv.gz')
    valid=d.valid.to_numpy()
    out={}
    for lib in LIB:
        print(lib)
        file=np.load(W/(lib+'.npz'))
        for form in ['raw','balanced']:
            for score,res in matrix_scores(full(file[form]),valid).items():
                if form=='balanced' and score in ('color','auto'): continue
                assert np.isfinite(res).all(),(lib,form,score)
                out[form+'_'+score+'_'+lib]=res
    for key in ('pc','transAB'):
        for lib in LIB:out[key+'_'+lib]=d.loc[valid,key+'_'+lib].to_numpy()
    write(pd.DataFrame(out,index=d.idx[valid]).reset_index(),'lab_profiles.tsv.gz')
def compare():
    m=np.load(W/'published.npz')
    z=np.load(W/'calculated.npz')
    assert (m['ids']==z['ids']).all()
    a=m['colors']; b=z['colors']
    diff=np.abs(a-b)
    q=pd.DataFrame({'cell':m['ids'],'n_published':np.isfinite(a).sum(1),'n_calculated':np.isfinite(b).sum(1),
                    'max_error':np.nanmax(diff,axis=1),'n_miss':(np.isfinite(a)!=np.isfinite(b)).sum(1),
                    'n_bad':(diff>1e-12).sum(1)})
    print(q.describe(),np.nanmax(diff),np.nanmean(diff))
    write(q,'color_checks.tsv.gz')
if __name__=='__main__':
    for k in sys.argv[1:]:
        {'reference':reference,'lab':lab,'compare':compare}[k]()
