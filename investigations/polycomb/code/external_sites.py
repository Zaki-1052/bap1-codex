# investigations/polycomb/code/external_sites.py
"""Map normal cerebellar GC H3K27me3 IPs and matched inputs to fixed landmarks.
Ramesh et al. supplementary gene labels remain distinct from physical peaks.
"""
from anchors import *
import re,json
import argparse
from collections import Counter

FB=RET/'matlik'
PUBLIC=RET/'ramesh'
def reference_points():
    out=[]
    for lab in ['ub','ac','atac','genes']:
        x=pd.read_parquet(RET/f'{lab}_anchor.parquet',columns=['landmark','chrom','center','eligible'],use_threads=False)
        out.append(x[x.eligible].copy())
    a=pd.concat(out,ignore_index=True)
    assert a.landmark.is_unique
    return a

def harmonize():
    meta=read(TAB/'matlik_tracks.tsv',dtype={'reps':str})
    assert len(meta)==25
    pair=[]
    for x in meta[meta.role.eq('IP')].itertuples():
        found=meta[(meta.age==x.age)&meta.role.eq('input')&meta.reps.map(lambda r:x.reps in r.split(','))]
        assert len(found)==1
        pair.append(dict(ip=x.gsm,input_gsm=found.gsm.iloc[0],stage=x.age,rep=x.reps))
    pair=pd.DataFrame(pair)
    write(pair,TAB/'matlik_pairs.tsv')
    a=reference_points()
    logs=[]
    files={r.gsm:np.load(FB/(r.gsm+'.npz')) for r in meta.itertuples()}
    columns=['landmark','chrom','center','eligible']
    out=[]
    for chrom,ix in a.groupby('chrom').indices.items():
        x=a.iloc[ix].reset_index(drop=True)
        z=np.column_stack([f[chrom] for f in files.values()])
        assert len(z)==(LENGTHS[chrom]+999)//1000
        # Rank a 5 kb window against clean 5 kb windows on the same chromosome.
        u=np.arange(len(z))*1000
        tiles=pd.DataFrame(dict(chrom=chrom,start=u,end=u+1000))
        clean_mask=clean(tiles).clean.to_numpy()&~overlap_mask(tiles,bed(GAPS))&(u+1000<=LENGTHS[chrom])
        v=np.zeros((len(z)+1,z.shape[1]+1))
        v[1:]=np.cumsum(np.c_[z,np.ones(len(z))]*clean_mask[:,None],axis=0,dtype=float)
        def mean(i,j):
            h=v[np.clip(j,0,len(z))]-v[np.clip(i,0,len(z))]
            return h[:,:-1]/np.maximum(h[:,-1:],1),h[:,-1]
        whole,complete=mean(np.arange(0,len(z),5),np.arange(0,len(z),5)+5)
        ref=whole[complete==5]
        c=x.center.to_numpy()//1000
        local,n=mean(c-2,c+3)
        left,m1=mean(c-50,c-10)
        right,m2=mean(c+11,c+51)
        flank=(left*m1[:,None]+right*m2[:,None])/np.maximum(m1+m2,1)[:,None]
        valid=n==5;both=np.minimum(m1,m2)>=28
        arrays={'clean5':valid,'cleanF':both}
        for j in pair.itertuples():
            ai,bi=[list(files).index(name) for name in [j.ip,j.input_gsm]]
            # Normalize each track to the median of all usable 5 kb bins. Keep original absolute signal too.
            mi,mb=np.median(ref[:,ai]),np.median(ref[:,bi])
            assert min(mi,mb)>0
            def logip(arr):
                return np.log2(arr[:,ai]/mi+.1)-np.log2(arr[:,bi]/mb+.1)
            label=f'{j.stage}_{j.rep}'
            ref_l=logip(ref)
            q=logip(local)
            pct=np.searchsorted(np.sort(ref_l),q,side='right')/len(ref_l)
            ip_pct=np.searchsorted(np.sort(ref[:,ai]),local[:,ai],side='right')/len(ref_l)
            arrays[label+'_IP']=np.where(valid,local[:,ai],np.nan)
            arrays[label+'_input']=np.where(valid,local[:,bi],np.nan)
            arrays[label+'_L']=np.where(valid,q,np.nan)
            arrays[label+'_range']=np.where(valid,pct,np.nan)
            arrays[label+'_IP_range']=np.where(valid,ip_pct,np.nan)
            arrays[label+'_flank']=np.where(both,logip(flank),np.nan)
            logs.append(dict(chrom=chrom,label=label,ip=j.ip,input_gsm=j.input_gsm,ref_n=len(ref_l),
                        med_ip=mi,med_input=mb,median_l=np.median(ref_l),p90_l=np.quantile(ref_l,.9),
                        p99_l=np.quantile(ref_l,.99),covered=int(valid.sum())))
        out.append(pd.concat([x[columns],pd.DataFrame(arrays)],axis=1))
    d=pd.concat(out,ignore_index=True)
    for f in files.values():f.close()
    for stage in ['P7','P12','P21']:
        rep=pair[pair.stage==stage].rep
        for name in ['IP','input','L','range','IP_range','flank']:
            set0=[f'{stage}_{i}_{name}' for i in rep]
            d[stage+'_'+name]=d[set0].mean(axis=1,skipna=False)
            # First two IPs in a stage share their input. Check sensitivity to grouping them.
            d[stage+'_'+name+'_pair']=(d[set0[:2]].mean(axis=1)+d[set0[2:]].sum(axis=1))/(len(set0)-1)
    d.to_parquet(RET/'external_me3.parquet',index=False,compression='zstd')
    write(pd.DataFrame(logs),TAB/'matlik_reference.tsv')
    print('external covered',d.shape,d.clean5.sum(),d.cleanF.sum(),flush=True)

def published():
    s2=PUBLIC/'elife-86273-supp2.xlsx';s3=PUBLIC/'elife-86273-supp3.xlsx'
    prom=pd.read_excel(s2,sheet_name='Figure 2A - H3K27me3',skiprows=2)
    pred=pd.read_excel(s3,sheet_name='Figure 2')
    groups={1:'Up',2:'Fast',3:'Slow'}
    assert len(prom)==1805 and pred.columns[::2].tolist()==['H3K27me3 Up','H3K27me3 Down (Fast)','H3K27me3 Down (Slow)']
    for k,label in groups.items():
        x=prom[prom.dendrogram_cut==k]
        assert Counter(x.id)==Counter(pred.iloc[:,2*(k-1)].dropna())
    prom['class']=prom.dendrogram_cut.map(groups)
    for stage in ['p7','p14','p60']:
        prom[stage]=prom[[f'{stage}_{i}' for i in [1,2,3]]].mean(axis=1,skipna=False)
    print('H3K27me3',prom.groupby('class')[['p7','p14','p60']].mean().to_string(),flush=True)
    write(prom,TAB/'ramesh_promoters.tsv.gz')
    # Exact string lists are used for testing directions. No date-like cell is silently renamed.
    rows=[]
    def add(values,name,cls):
        for v in values:
            if pd.notna(v):rows.append(dict(series=name,label=cls,name=str(v),text=isinstance(v,str)))
    for k,label in groups.items():
        add(prom.loc[prom.dendrogram_cut==k,'id'],'wt_me3',label)
    for sh,skip,colname,types in [('Figure 4D',2,'kdm_me3',['Up','Down']),
                                 ('Figure 5B',0,'zic_wt_loss',['Up','other']),
                                 ('Figure S7B',0,'zic_kdm_gain',['Up','other']),
                                 ('Figure 6D',0,'invitro_me3',['Up','Down'])]:
        t=pd.read_excel(s3,sheet_name=sh,skiprows=skip)
        for i,lab in enumerate(types):add(t.iloc[:,2*i],colname,lab)
    rx=pd.read_excel(s2,sheet_name='Figure S6 - Kdm6b-cKO',skiprows=2)
    rx['wt']=rx[['WT_1','WT_2']].mean(axis=1)
    rx['ko']=rx[['KO_1','KO_2']].mean(axis=1)
    rx['label']=np.where(rx.ko>rx.wt,'Up','Down')
    assert rx.label.eq('Up').sum()==111 and rx.label.eq('Down').sum()==150
    for who,g in rx.groupby('label'):add(g.id,'kdm_rna',who)
    a=pd.DataFrame(rows)
    a['unique_group']=a.groupby(['series','name']).label.transform('nunique').eq(1)
    # Some genes have both a slow and a fast declining peak. Their broad direction is unambiguous.
    wt=a[a.series=='wt_me3'].copy()
    wt['label']=wt.label.replace({'Fast':'Down','Slow':'Down'})
    wt['series']='wt_direction'
    wt['unique_group']=wt.groupby('name').label.transform('nunique').eq(1)
    a=pd.concat([a,wt],ignore_index=True)
    ge=read(OUT/'genes.tsv.gz')
    a['mapped']=a.name.isin(ge.loc[ge.clean&~ge.ambiguous_symbol,'name'])
    g=a[a.unique_group & a.text & a.mapped].drop_duplicates(['series','label','name'])
    print(g.groupby(['series','label']).size().to_string())
    write(a,TAB/'ramesh_lists.tsv.gz')
    write(g.pivot(index='name',columns='series',values='label').reset_index(),TAB/'ramesh_gene_map.tsv.gz')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('step',choices=['published','harmonize'])
    globals()[ap.parse_args().step]()
