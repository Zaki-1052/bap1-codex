# reviews/final/pool_relabel.py
"""How unusual is the observed separation under whole-pool label changes?

The tested genomic grid and chromatin labels stay fixed. Rebuild the screens
on all eligible coordinates. Swap the DNA labels for a whole sex-by-batch
pair at a time. Include the original label vector, which must reproduce.
"""
import argparse
import hashlib
import itertools
import os
from pathlib import Path
import sys
import time
import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.linalg import solve
import scipy

HERE=Path(__file__).resolve().parent
INV=HERE.parents[1]/'investigations'
AQ=INV/'acquisition'
REG=INV/'regulatory_dna/results'
W=Path(os.environ['WORK'])
TILES=W/'retained/acquisition/tiles'
SEQUENCE=['log_n','log_nref','gc','visible','log_tss','log_cgi','exon_bp','coding_body_bp','repeats_bp']
ASSAYS=['k4','ring','ac','atac']
SUBJECTS=['F1','F2','M1','M2']
ARMS=['Ac','KR']
BINARY=list(itertools.product([0,1],repeat=4))
CHROM=[f'chr{i}' for i in range(1,20)]
METRICS=['P12_control','adult_control','P12_effect','adult_effect','interaction','M','H']
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
sys.path.insert(0,str(AQ))
from stratified import fit


def checked_read(chrom,suffix,manifest,fields):
    p=TILES/f'{chrom}{suffix}.parquet'
    with p.open('rb') as fd: digest=hashlib.file_digest(fd,'sha256').hexdigest()
    assert digest==manifest.at[chrom,'sha256'],p
    x=pd.read_parquet(p,columns=['chrom','start']+fields,use_threads=False)
    assert x.chrom.eq(chrom).all() and x.start.is_unique
    return x


def recover():
    def manifest(name):
        return pd.read_table(AQ/'results'/name).dropna(subset=['sha256']).set_index('chrom',verify_integrity=True)
    md=pd.read_table(AQ/'results/libraries.tsv')
    org=pd.read_table(INV/'cohorts/results/adult_evoC.tsv')
    assert org.tag.nunique()==24 and org.groupby('sample').size().eq(3).all()
    keys=[]
    for stage in ['P12','adult']:
        for status in ['ctrl','mut']:
            for k in SUBJECTS:
                short=(f'P12-{status}-{k[0]}-{k[1]}' if stage=='P12' else f'{status}-{k[0]}'+('-B2' if k[1]=='2' else ''))
                keys.append('evoC-Bap1-'+short)
    assert list(md.sample_id)==keys and list(md.offset)==list(range(16))
    assert set(org['sample'])==set(keys[8:])
    print('DNA column order',keys)
    parts=[]
    m0,m1,m2=[manifest(n) for n in ['tiles.tsv','annotation_qc.tsv','profiles_base.tsv']]
    for chrom in CHROM:
        fields=[k+str(j) for k in ['total','hmc','mc','cov'] for j in range(16)]
        a=checked_read(chrom,'',m0,['n','nref','gc','clean','wide','visible']+fields)
        x=a.loc[a.clean & a.wide & (a.n>=5)].copy()
        y=checked_read(chrom,'_annotations',m1,['any_tss','island_unmasked','exon_bp','coding_body_bp','repeats_bp'])
        z=checked_read(chrom,'_base',m2,[k+s for k in ASSAYS for s in ['_d','_pool']])
        assert x.start.to_list()==z.start.to_list()
        x=x.merge(y,on=['chrom','start'],how='left',validate='1:1')
        assert not x.isna().any().any()
        for mark,s in zip(ASSAYS,[1,1,-1,1],strict=True):
            x[mark]=((z[mark+'_d']*s>.5)&(z[mark+'_pool']>=10)).to_numpy()
        x['log_n']=np.log2(x.n)
        x['log_nref']=np.log2(x.nref)
        x['log_tss']=np.log2(1.+x.any_tss)
        x['log_cgi']=np.log2(1.+x.island_unmasked)
        parts.append(x)
        print(chrom,len(x),flush=True)
    grid=pd.concat(parts,ignore_index=True)
    assert len(grid)==1478795
    return grid


def pair_ids(start,exchange):
    """Rows are the four strata, columns are assigned control then assigned mutant."""
    z=np.arange(start,start+4)
    x=np.stack([z,z+4],axis=1)
    exchange=np.asarray(exchange,dtype=bool)
    x[exchange]=x[exchange,::-1]
    return x


def screen_pairs(slot):
    return np.array([slot-1,slot+1])


def word(bits):return ''.join(map(str,bits))


def strata(x):
    # The count rule uses calibration values, which can be outside [0,100].
    bins=np.floor(x/[10,10,5,5]).astype(int)
    return np.unique(bins,axis=0,return_inverse=True)[1]


def report(out,method):
    by=pd.DataFrame(out)
    n=16 if method=='calibrated' else 256
    groups=['early_bits','adult_bits']
    assert len(by)==n*4*2*2
    assert by.groupby(groups+['arm']).size().eq(8).all()
    by.to_csv(HERE/f'{method}_swaps.tsv.gz',sep='\t',index=False,
              compression={'method':'gzip','mtime':0},float_format='%.12g')
    arm=by.groupby(groups+['arm'])[METRICS].mean()
    result=arm.xs('KR',level='arm')-arm.xs('Ac',level='arm')
    for label in ARMS:
        result[label]=arm.xs(label,level='arm').adult_effect
    result=result.reset_index()
    assert len(result)==n
    result.to_csv(HERE/f'{method}_assignments.tsv',sep='\t',index=False,float_format='%.12g')
    sums=[]
    for sub in ['both','adult','P12'] if n==256 else ['adult']:
        u=result
        if sub=='adult':u=u[u.early_bits=='0000']
        if sub=='P12':u=u[u.adult_bits=='0000']
        assert len(u)==(256 if sub=='both' else 16)
        for term in ['adult_effect','P12_effect','interaction','M','H','KR','Ac']:
            x=u[term].to_numpy()
            obs=u.loc[(u.early_bits=='0000')&(u.adult_bits=='0000'),term].item()
            sums.append(dict(swapped=sub,term=term,value=obs,reference_n=len(u),
                   smaller_equal=int((x<=obs+1.e-9).sum()),larger_equal=int((x>=obs-1.e-9).sum()),
                   absolute_at_least=int((abs(x)>=abs(obs)-1.e-9).sum()),
                   minimum=x.min(),maximum=x.max()))
    summary=pd.DataFrame(sums)
    summary.to_csv(HERE/f'{method}_extremes.tsv',sep='\t',index=False,float_format='%.12g')
    print(summary.to_string(index=False))


def audit_observed(record,ref,method):
    label=record['arm']
    if method=='calibrated':
        v=ref.loc[(record['P12'],record['adult'],record['test_sex'],{'KR':'case','Ac':'other'}[label])]
        cols=['total_P12_ctrl','total_adult_ctrl','total_P12','total_adult','total_interaction','mc_adult','hmc_adult']
        np.testing.assert_allclose([record[f] for f in METRICS],v[cols].to_numpy(float),atol=2e-6,rtol=1e-7)
    else:
        v=ref.loc[(record['P12']*10+record['adult'],label)]
        cols=['p12_WT','adult_WT','p12_effect','adult_effect','interaction','M','H']
        np.testing.assert_allclose([record[f] for f in METRICS],v[cols].to_numpy(float),atol=1.e-7,rtol=1.e-7)


def summarize(group,t,h,m,pair_y,pair_a,wt):
    c,k=pair_y
    a,b=pair_a
    assert abs(wt.sum()-1)<1.e-8 and wt.min()>=0
    v=t[:,k]-t[:,c]
    z=t[:,b]-t[:,a]
    y=np.column_stack([t[:,c],t[:,a],v,z,z-v,m[:,b]-m[:,a],h[:,b]-h[:,a]])
    return dict(**group,retained=int((wt>0).sum()),ess=1/(wt@wt),**dict(zip(METRICS,wt@y,strict=True)))


def state_arrays(d):
    return [d[[f'{k}{i}' for i in range(16)]].to_numpy(float) for k in ['total','hmc','mc']]


def simple(grid):
    # Only a region with a marker can contribute to these binned contrasts. No
    # regressions need training outside that subset in this simpler check.
    kr=grid.k4 & grid.ring
    x=grid[kr!=grid.ac]
    case=(~x.ac).to_numpy(dtype=int)
    t,h,m=state_arrays(x)
    out=[]
    reference=pd.read_table(REG/'replication_assignments.tsv.gz').query(
        "age=='gain' and source=='pooled' and design=='difference' and weight=='four_states'").set_index(['split','arm'])
    # At a fixed choice of discovery pools, all assignments of the other pools
    # yield the same eligibility and weights. Reuse only those two calculations.
    for e,a in itertools.product([1,2],repeat=2):
        i,j=screen_pairs(e),screen_pairs(a)
        for flags in BINARY:
            tag=np.asarray(flags)
            discovery=np.r_[i,j+8]+4*tag
            delta=t[:,discovery[2:]].mean(1)-t[:,discovery[:2]].mean(1)
            choose=delta>=20
            ids=discovery.reshape(2,2)
            tv=t[choose]
            hv=h[choose]
            mv=m[choose]
            arm=case[choose]
            bins=strata(np.column_stack([tv[:,ids].mean(2),hv[:,ids].mean(2)]))
            cells=np.zeros((bins.max()+1,2),int)
            np.add.at(cells,(bins,arm),1)
            weights=cells.min(1)[bins]/cells[bins,arm]
            assert np.isfinite(weights).all() and weights.sum()>0
            for alt in BINARY:
                ebit=np.zeros(4,int)
                abit=ebit.copy()
                ebit[i]=tag[:2]
                abit[j]=tag[2:]
                ebit[screen_pairs(3-e)]=alt[:2]
                abit[screen_pairs(3-a)]=alt[2:]
                young=pair_ids(0,ebit)[screen_pairs(3-e)]
                adult=pair_ids(8,abit)[screen_pairs(3-a)]
                assert not set(discovery)&set(np.r_[young.ravel(),adult.ravel()])
                info=dict(early_bits=word(ebit),adult_bits=word(abit),P12=e,adult=a,n=int(choose.sum()))
                for k,label in enumerate(ARMS):
                    wt=weights*(arm==k)
                    wt/=wt.sum()
                    compare=[summarize(dict(**info,test_sex=sex,arm=label),tv,hv,mv,young[s],adult[s],wt)
                             for s,sex in enumerate(['F','M'])]
                    out.extend(compare)
                    if not any(flags+alt):
                        mean={metric:np.mean([c[metric] for c in compare]) for metric in METRICS}
                        audit_observed({**compare[0],**mean},reference,'simple')
        print('bin check',e,a,len(out),flush=True)
    report(out,'binned')


def calibration(grid,discovery,targets,eligible):
    # Rebuild the 20-variable design and quadratic terms independently. Solving
    # several least-squares right-hand sides at once never mixes outcomes.
    obs=grid.loc[eligible]
    cols=[]
    for k in ['total','hmc','cov']:
        v=obs[[k+str(j) for j in discovery]].to_numpy(float)
        if k=='cov':v=np.log2(v/obs.n.to_numpy()[:,None])
        for a,b in [(0,1),(2,3)]:
            cols.extend([(v[:,a]+v[:,b])/2,abs(v[:,a]-v[:,b])])
    z=np.column_stack([*cols,obs[SEQUENCE[:4]].to_numpy(float),obs[ASSAYS].to_numpy(float)])
    assert z.shape[1]==20
    X=np.column_stack([z,*[z[:,[j]]*z[:,j:] for j in range(z.shape[1])]])
    classes=(obs.chrom.str[3:].astype(int).to_numpy()-1)%5
    assert X.shape[1]==230 and np.isfinite(X).all()
    y=obs[[k+str(j) for k in ['total','hmc'] for j in targets]].to_numpy(float)
    pred=np.zeros_like(y)
    for fold in range(5):
        test=classes==fold
        A=X[~test]
        center=A.mean(0)
        A-=center
        sd=A.std(0)
        sd[sd<1.e-10]=1.
        A/=sd
        b=y[~test]
        avg=b.mean(0)
        b-=avg
        beta=solve(A.T@A+5*np.eye(A.shape[1]),A.T@b,assume_a='pos')
        pred[test]=((X[test]-center)/sd)@beta+avg
    return pred


def calibrated(grid):
    start=time.monotonic()
    ref=pd.read_table(REG/'gain_quadratic_main_assignments.tsv.gz').query(
          "mode=='core' and model=='calibrated'").set_index(['early','adult','test_sex','arm'])
    metadata=pd.read_table(REG/'calibration_gain_quadratic.tsv').set_index('name')
    out=[]
    for e,a in itertools.product([1,2],repeat=2):
        i,j=screen_pairs(e),screen_pairs(a)
        test_y=pair_ids(0,[0]*4)[screen_pairs(3-e)]
        test_a=pair_ids(8,[0]*4)[screen_pairs(3-a)]
        cal_options=np.r_[test_y[:,0],test_a.ravel()]
        lookup={v:k for k,v in enumerate(cal_options)}
        for f0,f1 in itertools.product([0,1],repeat=2):
            discovery=np.r_[i,j+8+4*np.array([f0,f1])]
            assert not set(discovery)&set(cal_options)
            early=grid[['total'+str(v) for v in discovery[:2]]].to_numpy(float).mean(1)
            late=grid[['total'+str(v) for v in discovery[2:]]].to_numpy(float).mean(1)
            selected=late-early>=20
            v=grid[selected]
            pred=calibration(grid,discovery,cal_options,selected)
            both=(v.k4&v.ring).to_numpy()
            use=both!=v.ac.to_numpy()
            x=v.loc[use]
            t,h,m=state_arrays(x)
            seq=x[SEQUENCE].to_numpy(float)
            for sex,s in enumerate(['F','M']):
                ys=test_y[1-sex,0]
                for ad in [0,1]:
                    ls=test_a[1-sex,ad]
                    idx=np.array([lookup[ys],lookup[ls]])
                    pr=pred[:,np.r_[idx,idx+len(lookup)]]
                    if f0==f1==ad==0:
                        name=f'gain_quadratic_{e}{a}_{s}'
                        meta=metadata.loc[name]
                        assert (meta.n,meta.calibration_early,meta.calibration_adult)==(len(v),ys,ls)
                        z=pd.read_parquet(W/'retained/regulatory_dna'/(name+'.parquet'),use_threads=False)
                        assert np.array_equal(z[['chrom','start']].to_numpy(),v[['chrom','start']].to_numpy())
                        diff=abs(pr-z[['pred_p12','pred_adult','pred_p12h','pred_adulth']].to_numpy())
                        print(name,'max |prediction difference|',diff.max(),flush=True)
                        assert diff.max()<1.e-6
                    p=pr[use]
                    features=np.column_stack([p,p**2,p[:,0]*p[:,1],p[:,2]*p[:,3],p[:,0]*p[:,2],p[:,1]*p[:,3],seq])
                    weights,diag=fit(features,both[use],strata(p))
                    assert diag['status']=='supported'
                    for change in [0,1]:
                        abit=np.zeros(4,int)
                        abit[j]=[f0,f1]
                        abit[screen_pairs(3-a)[1-sex]]=ad
                        abit[screen_pairs(3-a)[sex]]=change
                        eval_y=test_y[sex]
                        eval_a=test_a[sex,[change,1-change]]
                        assert len(set(np.r_[discovery,ys,ls,eval_y,eval_a]))==10
                        info=dict(early_bits='0000',adult_bits=word(abit),P12=e,adult=a,test_sex=s,
                                  n=int(selected.sum()),max_imbalance=diag['max_standardized'])
                        for k,label in enumerate(ARMS):
                            row=summarize(dict(**info,arm=label),t,h,m,eval_y,eval_a,weights[k])
                            if not any(abit):audit_observed(row,ref,'calibrated')
                            out.append(row)
            print(e,a,f0,f1,len(out),round(time.monotonic()-start,2),flush=True)
    report(out,'calibrated')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('method',choices=['simple','calibrated','both'])
    arg=p.parse_args()
    print('Python',sys.version,'numpy',np.__version__,'scipy',scipy.__version__,'pandas',pd.__version__,'pyarrow',pa.__version__)
    print('Uses balancing implementation',hashlib.sha256((AQ/'stratified.py').read_bytes()).hexdigest())
    grid=recover()
    if arg.method in ['simple','both']: simple(grid)
    if arg.method in ['calibrated','both']: calibrated(grid)
