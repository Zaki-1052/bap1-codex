# investigations/contacts/code/features.py
"""Construct one row per promoter, keeping contact and linear weights separate."""
from common import *
from contact_data import OFFSETS,PAIR,STUDY,load_oe
from dataclasses import dataclass
import argparse

DIST=np.abs(OFFSETS)
BANDS={'20_50':(DIST>=4)&(DIST<10),'50_200':(DIST>=10)&(DIST<40),
       '200_1000':(DIST>=40)&(DIST<=200),'20_1000':PAIR}
HOLDOUT=['chr2','chr5','chr10','chr14','chr19']
EPS=.2

def transformed_pair(x,y,pseudo):
    return np.log2(x+pseudo), np.log2((y+pseudo)/(x+pseudo))

def base_covariates(g):
    z={'local_length':np.log2(g.length),'local_close':np.log1p(g.adjacent_tss_count),
       'local_shares':g.coding_tss_shared.astype(int),'local_ctcf':np.log1p(g.ctcf_n),
       'local_k4':np.log1p(g.k4me3_n),'local_elements':np.log1p(g.local_n)}
    for assay in ['ac','atac']:
        for label,prefix,scale,offset in [
            ('local_tss','tss_',1.,.2),('body','',1000/g.length,.1),('local_flank','local_',1.,.2)]:
            z[f'{label}_{assay}'],z[f'{label}_d{assay}']=transformed_pair(
                g[f'{prefix}{assay}_wt']*scale,g[f'{prefix}{assay}_ko']*scale,offset)
    for loc,label in [('gene','body'),('prom','local')]:
        for mark in ['ATAC','H3K27ac','H2AK119ub','H3K27me3','Ring1B']:
            pre=f'adult_{loc}_{mark}_'
            for stat in ['ctrl','change','n']:
                arr=g[pre+stat]
                z[f'{label}_{mark}_{stat}']=np.log1p(arr) if stat=='n' else arr
    z['domain_A']=g.adult_pc_wt.fillna(0.)
    z['domain_shift']=g.adult_pc_change.fillna(0.)
    z['domain_missing']=g.adult_pc_wt.isna().astype(int)
    return z

def per_group(a0,a1,n,valid,cvals,q,sel,tag,linear,activity_reg=True):
    """In a band, give equal weight to equally distant elements before adding contact."""
    weight=np.where(sel&valid,4/np.maximum(1,DIST),0.)
    wA=weight*(a0+a1)/2
    wD=weight*(a1-a0)
    act=wA.sum(axis=1)
    da=wD.sum(axis=1)/(act+EPS)
    total=np.einsum('ij,ijk->ik',wA,cvals)
    wc=total.mean(axis=1)
    if linear:
        q[f'linear_{tag}_sum']=np.log1p(act)
        q[f'linear_{tag}_diff']=da
        q[f'linear_{tag}_count']=np.log1p(np.sum(n*(sel&valid),axis=1))
        q[f'linear_{tag}_abs']=np.abs(wD).sum(axis=1)/(act+EPS)
        if activity_reg:
            q[f'linear_{tag}_up']=np.maximum(np.where(sel&valid,a1-a0,0.).max(axis=1),0.)
            q[f'linear_{tag}_down']=np.minimum(np.where(sel&valid,a1-a0,0.).min(axis=1),0.)
    if activity_reg:
        q[f'pref_{tag}_diff']=np.einsum('ij,ij->i',wD,cvals.mean(axis=2))/(wc+EPS)-da
        q[f'pref_{tag}_strength']=np.log2((wc+EPS)/(act+EPS))
        q[f'dyn_{tag}']=(total[:,3:].mean(axis=1)-total[:,:3].mean(axis=1))/(wc+EPS)
        if tag.endswith('20_1000'):
            for i,s in enumerate(SAMPLES): q[f'rep_{tag}_{s}']=total[:,i]/(wc+EPS)

def feature_path(age,method,width,variant):
    return STUDY/f'features_{age}_{method}_{width}_{variant}.parquet'

def build(age,method,width,variant):
    bins=pd.read_parquet(CACHE/'bins.parquet')
    g=pd.read_parquet(CACHE/'annotated_genes.parquet')
    c=load_oe(age,method,width)
    assert c.shape==(len(g),len(OFFSETS),6)
    genes=g.loc[g.primary]
    out=[]
    for chrom in AUTOS:
        v=genes.loc[genes.chrom.eq(chrom)]
        b=bins[bins.chrom.eq(chrom)]
        assert np.array_equal(b.bin.to_numpy(),np.arange(len(b)))
        tb=v.tbin.to_numpy()[:,None]
        pos=(tb+OFFSETS[None,:]).clip(0,len(b)-1)
        def array(col): return b[col].to_numpy()[pos]
        z=c[v.index,:,:]
        valid=np.isfinite(z[:,:,0])
        z=np.where(valid[:,:,None],z,0.)
        assert np.isfinite(z).all()
        assert not valid[:,~PAIR].any()
        q=base_covariates(v)
        q['audit_valid']=valid.sum(axis=1)/PAIR.sum()
        q['audit_candidates']=np.sum(valid&(array('reg_n')>0),axis=1)
        q['audit_elements']=np.sum(array('reg_n')*valid,axis=1)
        q['audit_primary']=(q['audit_valid']>=.5)&(q['audit_candidates']>0)
        typ={'strict':'strict','intergenic':'intergenic'}.get(variant,'reg')
        location=np.ones_like(valid)
        if variant in ['extragenic','intragenic','upstream','downstream']:
            left=v.start.to_numpy()[:,None]
            right=v.end.to_numpy()[:,None]
            outside_lo=((pos+1)*RES<=left-5000)
            outside_hi=(pos*RES>=right+5000)
            if variant=='extragenic': location=outside_lo|outside_hi
            if variant=='intragenic': location=(pos*RES>=left)&((pos+1)*RES<=right)
            if variant=='upstream': location=np.where(v.strand.to_numpy()[:,None]=='+',outside_lo,outside_hi)
            if variant=='downstream': location=np.where(v.strand.to_numpy()[:,None]=='-',outside_lo,outside_hi)
        elif variant=='interior_distance':
            location=(DIST>=5)&(DIST<=199)
        elif variant not in ['reg','strict','intergenic']: raise ValueError(variant)
        a0=array(typ+'_act_wt')
        a1=array(typ+'_act_ko')
        n=array(typ+'_n')
        q['audit_testable']=np.sum((n>0)&valid&location,axis=1)
        p0=array('prom_act_wt'); p1=array('prom_act_ko'); pn=array('prom_n')
        quiet=(array('reg_n')==0)&(pn==0)
        side=OFFSETS[None,:]*np.where(v.strand.eq('+'),1,-1)[:,None]
        for label,band in BANDS.items():
            per_group(a0,a1,n,valid,z,q,band&location,'reg_'+label,True)
            per_group(p0,p1,pn,valid,z,q,band,'prom_'+label,True,False)
            # A broad change at nearly all noncandidate regions may reflect contact
            # concentration in the gene body or region rather than specific targeting.
            for name,mask in [('quiet',quiet),('up',quiet&(side<0)),('down',quiet&(side>0))]:
                w=np.where(mask&valid&band,4/np.maximum(1,DIST),0.)
                byrep=np.einsum('ij,ijk->ik',w,z)
                mean=byrep.mean(axis=1)
                pre=f'background_{name}_{label}'
                q[pre+'_mean']=np.log2((mean+EPS)/(w.sum(axis=1)+EPS))
                q[pre+'_diff']=(byrep[:,3:].mean(axis=1)-byrep[:,:3].mean(axis=1))/(mean+EPS)
                if name=='quiet' and label=='20_1000':
                    for j,s in enumerate(SAMPLES): q[f'rep_quiet_{s}']=byrep[:,j]/(mean+EPS)
        q['audit_maxabs']=np.max(z,axis=(1,2))
        features=pd.DataFrame(q,index=v.index)
        assert np.isfinite(features.values.astype(float)).all()
        out.append(features)
    f=pd.concat(out).sort_index()
    source=genes[['chrom','start','end','strand','tss','name','Ensembl_ID','length','gene_clean',
                  'adult_lfc','adult_mean','adult_se','adult_padj','P13_lfc','P13_mean','P13_se','P13_padj']]
    assert f.index.equals(source.index)
    f=pd.concat([source,f],axis=1)
    print(age,method,width,variant,f.shape)
    print(f.loc[:,[c for c in f if c.startswith('audit_')]].describe().T)
    print(f.groupby('audit_primary').agg(n=('name','size'),n_covered=('audit_testable',lambda x:(x>0).sum())))
    f.to_parquet(feature_path(age,method,width,variant),index=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('age',choices=AGES)
    parser.add_argument('method',choices=['raw','vc','ice'])
    parser.add_argument('width',type=int,choices=[1,3])
    parser.add_argument('variant',nargs='+')
    args=parser.parse_args()
    info()
    for v in args.variant: build(args.age,args.method,args.width,v)
