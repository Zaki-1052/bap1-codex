# investigations/polycomb/code/pif_frames.py
"""Construct the independent normal progenitor contact frame and H2AK119ub subset."""
from anchors import *
from zic_contacts import SAMPLES,AGES,METHODS,RES,CRES
from scipy.ndimage import minimum_filter1d

PUB=RET/'riegman'
LIN=W/'retained/lineage'
MAP=W/'retained/contacts'
SCOPE={'training':[k for k in AUTO if k not in HOLDOUT+['chr9']],'holdout':HOLDOUT}
VARS=['nref','ncg','ncg_frac','distance_tss','cgi','accessibility','distal','pc_c','pc_d','e_pc_c','e_pc_d','sum_c','sum_d','e_sum_c','e_sum_d','hmc_d','e_hmc_d','atac_c','atac_d','ac_c','ac_d','ub_c','ub_d','me3_c','me3_d','me3_a_d','me3_b_d','k36me2_c','k36me2_d','k36me3_d','ring_c','ring_d','k27me1_c','e_me3_c','e_me3_d','e_ub_c','e_ub_d','e_ac_c','e_ac_d']
COVS=['cluster','chrom','bait_start','bait_end','pif_start','pif_end','active','interaction_ID','tss','multiple_tss','gene','bait','partner','distance','right','center','id','priority']

def side(x,tag):
    return x[[tag+'_'+a for a in COLUMNS]].set_axis(COLUMNS,axis=1)

def baits():
    a=pd.read_parquet(PUB/'contacts.parquet',use_threads=False)
    a=a[a.bait_chrom.isin(AUTO)&a.bait_chrom.ne('chr9')].reset_index(drop=True)
    q=side(a,'bait').drop_duplicates().reset_index(drop=True)
    g=read(OUT/'genes.tsv.gz')
    t=g.assign(start=g.tss,end=g.tss+1)
    i,j=find_overlaps(q,t).T
    z=q.iloc[i].copy()
    z['tss']=t.tss.to_numpy()[j]
    z['gene']=t.name.to_numpy()[j]
    z['n']=1
    z['multiple_tss']=z.groupby(COLUMNS).n.transform('sum').gt(1)
    z['distance']=(z.start+z.end-2*z.tss).abs()
    z=z.sort_values(COLUMNS+['distance','gene']).drop_duplicates(COLUMNS)
    z=z.rename(columns={k:'bait_'+k for k in COLUMNS})[['bait_'+k for k in COLUMNS]+['tss','multiple_tss','gene']]
    y=a.merge(z,on=['bait_'+k for k in COLUMNS],validate='many_to_one')
    y['chrom']=y.bait_chrom
    y['bait']=y.tss//RES
    print('P7 nonchr9 autosome pairs',len(a),'active',a.active.sum(),'matching coding TSS',len(y),'active',y.active.sum())
    return y

def peak_loci(pairs,kind):
    if kind=='P7':
        x=pd.read_parquet(LIN/'loci/anchors.parquet',use_threads=False)
        z=pd.read_parquet(LIN/'gc_cpm.parquet',use_threads=False)
        assert np.array_equal(x.order,np.arange(len(x))) and x.order.equals(z.order)
        post=[k for k in z if k.endswith(':GCP_postnatal')]
        assert len(post)==4
        x['priority']=x['accessibility']=z[post].mean(axis=1)
        x['id']=x.order
        x['distance_tss']=x.tss_distance
        x=x[x.clean&x.priority.gt(0)].copy().reset_index(drop=True)
        y=pairs[pairs.active]
    elif kind=='ub':
        a=read(TAB/'joint_sites_all.tsv.gz')
        q=pd.read_parquet(RET/'ub_anchor.parquet',use_threads=False)
        p=pd.read_parquet(RET/'ub_local.parquet',use_threads=False)
        assert q.row.equals(p.row)
        x=q.merge(a[['landmark','center','chrom','ac_d']],on=['landmark','center','chrom'],validate='one_to_one')
        assert len(x)==4752
        x['id']=x.row
        x['priority']=p.set_index('row').ac_c.loc[x.id].to_numpy()
        x['accessibility']=np.nan
        x['distance_tss']=x.tss_dist
        x['distal']=x.tss_dist.gt(2000)&~x.cgi
        y=pairs
    else:raise ValueError(kind)
    i,j=find_overlaps(side(y,'pif'),point(x)).T
    p=y.iloc[i].copy().reset_index(drop=True)
    for k in ['id','center','priority','accessibility','distance_tss','cgi','distal']:
        p[k]=x[k].to_numpy()[j]
    p=p.sort_values(['interaction_ID','priority','center'],ascending=[True,False,True]).drop_duplicates('interaction_ID')
    p['partner']=p.center//RES
    p['right']=p.partner.gt(p.bait)
    p['distance']=(p.partner-p.bait).abs()*RES
    p['cluster']=p.chrom+'_'+p.bait.astype(str)
    assert (p.center.ge(p.pif_start)&p.center.lt(p.pif_end)).all()
    print(kind,'center within PIF',len(p))
    return p[p.distance.between(50000,1000000)].reset_index(drop=True)

def signals(kind,links):
    ids=links.id.unique()
    if kind=='P7':
        a=pd.read_parquet(LIN/'loci/local.parquet',use_threads=False).set_index('index_anchor',verify_integrity=True).loc[ids].reset_index()
        a['id']=a.index_anchor
    else:
        a=fetch('ub','local').set_index('row',verify_integrity=True).loc[ids].reset_index()
        a['id']=a.row
    a['center']=a.start+2000
    assert (a.end-a.start==4001).all()
    z=a[['id','chrom','center','ncg','nref']].copy()
    z['ncg_frac']=z.ncg/z.nref.replace(0,np.nan)
    for age in ['adult','P13']:
        v=pc_at(a,age)
        for field,k in [('c','wt'),('d','delta')]:
            z[('pc_' if age=='adult' else 'e_pc_')+field]=v[k].where(v.clean.eq(True))
    z=pd.concat([z,summarize(a),cgsummary(a)],axis=1)
    d=links.merge(z,on=['id','chrom','center'],validate='many_to_one')
    assert len(d)==len(links)
    assert d.distal.notna().all()
    if kind=='P7':assert d.accessibility.notna().all()
    else:assert d.accessibility.isna().all()
    if kind=='ub':
        control=read(TAB/'joint_sites_all.tsv.gz').set_index('landmark').loc['ub_'+d.id.astype(str)]
        np.testing.assert_allclose(d.me3_d,control.me3_d,atol=1e-6)
    return d[COVS+VARS]

def valid_grids():
    valid={}
    for age in AGES:
        for scheme in METHODS:
            d=pd.read_parquet(MAP/f'promoter_contacts/{age}_{scheme}_weights.parquet',columns=['chrom','start','valid'],use_threads=False)
            for chrom,q in d.groupby('chrom'):
                assert np.array_equal(q.start,np.arange(len(q))*RES)
                if chrom not in valid:valid[chrom]=np.ones(len(q),dtype=bool)
                valid[chrom]&=q.valid.to_numpy()
    return {k:minimum_filter1d(x.astype(np.int8),size=3,mode='constant',cval=0).astype(bool) for k,x in valid.items()}

def prune(x):
    # Neither side is selected on the basis of measured Hi-C differences.
    q=x.sort_values(['cluster','priority','center','interaction_ID'],ascending=[True,False,True,True])
    q=q.drop_duplicates(['cluster','partner'])
    keep=[]
    for _,v in q.groupby('cluster',sort=False):
        saved=[]
        for idx,bin_id in zip(v.index,v.partner):
            if all(abs(bin_id-k)>=3 for k in saved):
                keep.append(idx)
                saved.append(bin_id)
    z=q.loc[keep].sort_values(['chrom','bait','partner'])
    assert z.groupby('cluster').partner.diff().dropna().ge(3).all()
    return z

SHIFTS=np.array([-15,-10,-5,5,10,15])
CONTROL={'same':(SHIFTS,SHIFTS),'bait':(0,SHIFTS),'partner':(SHIFTS,0)}
def shift_indices(x,ok,side):
    a,b=CONTROL[side]
    i=x.bait.to_numpy()[:,None]+np.broadcast_to(a,SHIFTS.shape)[None,:]
    j=x.partner.to_numpy()[:,None]+np.broadcast_to(b,SHIFTS.shape)[None,:]
    inner=(i>0)&(j>0)&(i<len(ok)-1)&(j<len(ok)-1)
    u=np.clip(i,1,len(ok)-2)
    v=np.clip(j,1,len(ok)-2)
    valid=inner&ok[u]&ok[v]&(np.abs(v-u)>=4)
    return u,v,valid

def subset(x,valid,kind):
    records=[]
    d=x.copy()
    for chrom,idx in d.groupby('chrom').indices.items():
        y=d.iloc[idx]
        ok=valid[chrom]
        d.loc[idx,'usable']=ok[y.bait]&ok[y.partner]
        for side in CONTROL:d.loc[idx,'n_'+side]=shift_indices(y,ok,side)[2].sum(axis=1)
    z=d[d.usable.eq(True)&d.n_same.ge(3)&d.n_bait.ge(2)&d.n_partner.ge(2)].copy()
    u=prune(z)
    for scope,chroms in SCOPE.items():
        for step,t in [('fixed_range',d),('complete',z),('disjoint',u),('multiple',u[u.groupby('cluster').cluster.transform('size')>=2])]:
            q=t[t.chrom.isin(chroms)]
            records.append([kind,scope,step,len(q),q.cluster.nunique(),q.id.nunique(),q.chrom.nunique(),q.gene.nunique(),q.multiple_tss.sum(),q.active.sum()])
    return u,pd.DataFrame(records,columns=['panel','scope','step','pairs','promoters','sites','chromosomes','gene_names','ties','active'])

def main():
    common=baits()
    valid=valid_grids()
    print('common usable bins',sum(y.sum() for y in valid.values()))
    selected=[];trace=[]
    for kind in ['P7','ub']:
        source=peak_loci(common,kind)
        post,rows=subset(source,valid,kind)
        scored=signals(kind,post).assign(panel=kind)
        selected.append(scored);trace.append(rows)
    d=pd.concat(selected,ignore_index=True)
    trace=pd.concat(trace,ignore_index=True)
    print(trace.to_string(index=False))
    assert d.columns.is_unique and not d.duplicated(['panel','cluster','partner']).any()
    d['scope']=np.where(d.chrom.isin(HOLDOUT),'holdout','training')
    d['key']=d.chrom+'_'+d.bait.astype(str)+'_'+d.partner.astype(str)
    write(trace,TAB/'pif_flow.tsv')
    d.to_parquet(PUB/'sites.parquet',index=False,compression='zstd')
    print('saved',len(d),hash_file(PUB/'sites.parquet'))
if __name__=='__main__':main()
