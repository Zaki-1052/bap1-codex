# synthesis/code/verify_chemistry.py
"""Independently re-form the high and low DNA comparisons, optionally reading the pilot coverage files."""
from pathlib import Path
import argparse
import hashlib
import os
import sys
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t

ROOT=Path(__file__).resolve().parents[2]
G=ROOT/'investigations/gene_contacts/results'
if not __debug__:
    raise RuntimeError('Use Python without -O')

def close(x,y,atol=2e-8):
    np.testing.assert_allclose(np.asarray(x,dtype=float),np.asarray(y,dtype=float),atol=atol,rtol=0)

def read_pilot(z):
    """Recover all stored pilot counts directly from original Bismark columns."""
    src=pd.read_table(ROOT/'results/core/wgbs_samples.tsv')
    cnum=z.chrom.str[3:].astype('i8').to_numpy()
    key=10**9*cnum+z.pos.to_numpy()
    assert (np.diff(key)>1).all()
    both=np.stack([key+1,key+2],axis=1).ravel()
    positions=pd.Index(both)
    assert positions.is_unique
    for r in src.itertuples():
        source=Path(r.file)
        if 'REPOS' in os.environ:
            source=Path(os.environ['REPOS'])/source.relative_to('/data2/codex/repos')
        with source.open('rb') as f:
            assert hashlib.file_digest(f,'sha256').hexdigest()==r.sha256
        m=np.zeros(len(both),'i8')
        n=np.zeros_like(m)
        c=0
        for block in pd.read_table(source,names=['chr','base','end','pct','m','u'],chunksize=750000,
                                   dtype={'chr':'category','base':'i8','m':'i8','u':'i8'}):
            c+=len(block)
            assert np.array_equal(block.base,block.end)
            for chrom,p in block.groupby('chr',observed=True):
                if not chrom.startswith('chr') or not chrom[3:].isdigit() or int(chrom[3:])>19:
                    continue
                loc=positions.get_indexer(p.base.to_numpy()+10**9*int(chrom[3:]))
                ok=loc>=0
                j=loc[ok]
                assert not np.any(n[j]) and len(np.unique(j))==len(j)
                n[j]=(p.m+p.u).to_numpy()[ok]
                m[j]=p.m.to_numpy()[ok]
        assert int(r.n_rows)==c
        for v,term in [(m,'mod'),(n,'n')]:
            levels=z[['W_'+r.sample_id+'_'+k+'_'+term for k in ['p','m']]].to_numpy().ravel()
            np.testing.assert_array_equal(v,levels)
        print('Bismark direct',r.sample_id,c,'rows;',int(n.sum()),'calls at selected sites matched.',flush=True)

def exposure(data,z):
    k=['chrom','start','gene']
    t=data[k+['ac20']].copy()
    b=pd.read_parquet(G/'secondary.parquet',use_threads=False)
    assert b[k].equals(t[k])
    t['P21ratio']=np.log2((b.P21_IP+.01)/(b.P21_input+.01))
    for lab in ('ac20','P21ratio'):
        u=t.groupby('gene')[lab].mean().sort_values()
        top=set(u.index[-584:])
        d=t.sort_values(['gene',lab,'start'])
        a=d.groupby('gene').cumcount()
        n=d.groupby('gene').gene.transform('size')
        d=d.assign(sign=np.where(a<n//5,-1,np.where(a>=n-n//5,1,0)),top=d.gene.isin(top))
        right=d.set_index(k).loc[pd.MultiIndex.from_frame(z[k])]
        assert np.array_equal(z[lab+'_q'].to_numpy()==5,right.top)
        assert np.array_equal(z[lab+'_tail'].to_numpy(),right.sign)
    print('Recovered both rankings for every retained site.',len(z))

def measure(a,v,lab,test,vars_,name,counts):
    # One signed change per gene, then the mean and 19 individual omissions.
    q=a[lab+'_tail'].to_numpy()
    ok=q!=0
    mask=a[lab+'_q'].eq(5)
    d=pd.DataFrame(v[ok],columns=vars_)
    d['gene']=a.gene.to_numpy()[ok]
    d['chrom']=a.chrom.to_numpy()[ok]
    d['arm']=q[ok]
    d['top']=mask.to_numpy()[ok]
    means=d.groupby(['gene','chrom','top','arm'])[vars_].mean().unstack('arm')
    n=d.groupby(['gene','chrom','top','arm']).size().unstack()
    valid=n.dropna().index
    means=means.loc[valid]
    q=means.xs(1,axis=1,level=1)-means.xs(-1,axis=1,level=1)
    results={}
    for g,flag in [('top',True),('rest',False)]:
        per=q.xs(flag,level='top')
        obs=n.loc[valid].xs(flag,level='top')
        assert len(obs)==len(per) and len(obs)>=30
        p=np.stack([per.mean().values]+[per.loc[per.index.get_level_values('chrom')!=f'chr{i}'].mean().values for i in range(1,20)])
        results[g]=p
        expected=test[test.group==g].set_index('measure').loc[vars_]
        assert expected.genes.eq(len(per)).all()
        assert expected.high_sites.eq(obs[1].sum()).all() and expected.low_sites.eq(obs[-1].sum()).all()
    results['top_minus_rest']=results['top']-results['rest']
    for g,p in results.items():
        exp=test[test.group==g].set_index('measure').loc[vars_]
        half=t.ppf(.975,18)*np.sqrt(18)*np.std(p[1:],axis=0)
        close(exp.gap,p[0]);close(exp.lo,p[0]-half);close(exp.hi,p[0]+half)
        counts.append(len(exp))
    print(name,lab,'top',dict(zip(vars_,results['top'][0].round(4),strict=True)))

def main(raw):
    a=pd.read_parquet(G/'chemistry_sites.parquet',use_threads=False)
    assert len(a)==531775 and a.EM.sum()==28680 and a.pilot.sum()==511140
    exposure(pd.read_parquet(G/'scale_input.parquet',use_threads=False),a)
    if raw:
        read_pilot(a)
    tab=pd.read_table(G/'chemistry_check.tsv').query("weight=='paired_genes'")
    tests=[]
    z=a[a.EM].copy().reset_index(drop=True)
    panel=pd.read_parquet(ROOT/'investigations/direction/results/em_panel.parquet',use_threads=False)
    panel['pos']=panel.pos0
    ix=pd.MultiIndex.from_frame(panel[['chrom','pos']]).get_indexer(pd.MultiIndex.from_frame(z[['chrom','pos']]))
    assert min(ix)>=0
    assert np.array_equal(z.background,panel.background.iloc[ix])
    assert np.array_equal(z['tail'],panel['tail'].iloc[ix])
    lib=pd.read_table(ROOT/'investigations/acquisition/results/libraries.tsv')
    bridge=pd.read_table(ROOT/'investigations/cohorts/results/deep_EM_evoC.tsv').drop_duplicates('sample').set_index('sample')
    with ZipFile(ROOT/'investigations/em_strands/input/cg_strands.zip') as em, ZipFile(ROOT/'investigations/evoc_strands/input/evoc_strands.zip') as ev:
        rates=[];depth=[]
        for u in lib.loc[lib.stage=='adult'].itertuples():
            tag=bridge.loc[u.sample_id,'em_sample']
            b=np.frombuffer(ev.read(u.sample_id+'.bin'),'<u2').reshape(-1,2,5)[ix].sum(1)
            close(100*b[:,2]/(b[:,2]+b[:,3]),z['T'+str(u.offset)],5e-6)
            r=np.frombuffer(em.read(tag+'.bin'),dtype=[('depth','<u4'),('pct','<u2')]).reshape(-1,2)[ix]
            den=r['depth'].astype(float)
            num=(den*r['pct']/10000.).round()
            np.testing.assert_array_equal(den,z[[tag+'_'+k+'_n' for k in ['p','m']]])
            np.testing.assert_array_equal(num,z[[tag+'_'+k+'_mod' for k in ['p','m']]])
            rates.append((100*num/np.maximum(den,1)).mean(1));depth.append(den.min(1))
        print('EM count and evoC dyad fraction comparison',len(z),'sites, eight pools.')
    x=np.stack(rates,axis=1)
    u=z[[f'T{j}' for j in range(8,16)]].to_numpy('f8')
    vx=x[:,4:].mean(1)-x[:,:4].mean(1)
    vu=u[:,4:].mean(1)-u[:,:4].mean(1)
    for tag,f in [('random','background'),('developmental','tail')]:
        for minobs in [1,3]:
            ok=z[f].to_numpy()&(np.min(depth,axis=0)>=minobs)
            for lab in ('ac20','P21ratio'):
                df=tab.query("assay=='EM' and minimum==@minobs and ranking==@lab and panel==@tag")
                measure(z[ok],np.column_stack([vx,vu,vx-vu])[ok],lab,df,['EM','evoC','EM_minus_evoC'],tag+str(minobs),tests)
    z=a[a.pilot].reset_index(drop=True)
    for cn,mt,key in [(3139,3391,'matched_1'),(3200,3201,'matched_2'),(3139,3201,'cross_1'),(3200,3391,'cross_2')]:
        def pilot(s):
            d=z[[f'W_{s}_{k}_n' for k in ['p','m']]].sum(axis=1)
            m=z[[f'W_{s}_{k}_mod' for k in ['p','m']]].sum(axis=1)
            return (100*m/d.replace(0,np.nan)).to_numpy()
        y=pilot('mut_'+str(mt))-pilot('ctrl_'+str(cn))
        ok=np.isfinite(y)
        u=z[[f'T{j}' for j in range(8,16)]].to_numpy('f8')
        vv=u[:,4:]-u[:,:4]
        cmp=np.column_stack([y,vv.mean(1),vv[:,:2].mean(1)])
        for lab in ('ac20','P21ratio'):
            df=tab.query("assay=='WGBS' and panel=='dyad' and ranking==@lab and samples==@key")
            measure(z[ok],cmp[ok],lab,df,['WGBS','evoC','evoC_female'],key,tests)
    print('Primary matched-site estimates and chromosome limits checked',sum(tests))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--raw-wgbs',action='store_true',help='Read the four original .cov.gz files from repos')
    main(parser.parse_args().raw_wgbs)
