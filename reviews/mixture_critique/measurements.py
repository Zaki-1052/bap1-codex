# reviews/mixture_critique/measurements.py
"""Rebuild exact reported strata from individual nuclei and library arrays."""
import hashlib
import os
import platform
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import pyarrow

pyarrow.set_cpu_count(1)
pyarrow.set_io_thread_count(1)
ROOT = Path(os.environ['RESEARCH'])
RAW = Path(os.environ["WORK"])/"retained/direction"
ACQ = ROOT/"investigations/acquisition/results"
PRIOR = ROOT/"investigations/direction/results"
OUT = Path(os.environ['REVIEW'])/"results"
SCREENS = ("11","12","21","22")
SEXES = ("female","male")
SEVEN = ["Granule","Purkinje","Golgi","MLI","MLI_Cdh22","Bergmann","Oligo"]
TWELVE = [*SEVEN,"Astro","Endo","OPC","PLI","VLMC"]
RANDOM = 986412
DRAWS = 5000


def read(path):
    return pd.read_csv(path, sep="\t")


def check(file, sha):
    with open(file, 'rb') as f:
        actual = hashlib.sha256(f.read()).hexdigest()
    if actual != sha:
        raise ValueError(f"Input hash mismatch {file}: {actual}")


def log_inputs():
    print(platform.python_version(),np.__version__,pd.__version__,pyarrow.__version__,scipy.__version__)
    for f in [ACQ/'libraries.tsv',ACQ/'panel_files.tsv', PRIOR/'common.tsv', PRIOR/'atlas_counts.tsv',
              PRIOR/'files_pilot.tsv',PRIOR/'mature_observed.tsv.gz',PRIOR/'mature_limits.tsv.gz',
              PRIOR/'mature_pilot.tsv']:
        print(f,hashlib.sha256(f.read_bytes()).hexdigest())


def save(rows, name):
    frame = pd.DataFrame(rows)
    assert len(frame) > 0
    frame.to_csv(OUT/name, sep="\t", index=False, float_format="%.12g")
    return frame


def arms():
    check(ACQ/'windows.parquet',read(ACQ/'panel_files.tsv').set_index("file").at["windows.parquet","sha256"])
    cols = ['chrom','start','n','k4_pool','k4_d','ring_pool','ring_d','ac_pool','ac_d','flag_both',
            'flag_ac_loss',*[f'gain{s}' for s in SCREENS]]
    q = pd.read_parquet(ACQ/'windows.parquet', columns=cols, use_threads=False)
    assert len(q)==131550 and not q.duplicated(['chrom','start']).any()
    first = (q.k4_pool>=10)&(q.k4_d>.5)&(q.ring_pool>=10)&(q.ring_d>.5)
    second = (q.ac_pool>=10)&(q.ac_d<-.5)
    np.testing.assert_array_equal(q.flag_both,first)
    np.testing.assert_array_equal(q.flag_ac_loss,second)
    q['arm'] = np.where(first&~second,'A',np.where(second&~first,'B','other'))
    q['chrom'] = q.chrom.str[3:].astype(int)
    return q.sort_values(['chrom','start']).reset_index(drop=True)


def laboratory():
    libs = read(ACQ/'libraries.tsv')
    assert list(libs.offset)==list(range(16))
    libs['rep'] = np.where(libs.stage=='adult',libs.batch,libs.sample_id.str[-1].replace(
        {'F':'1','M':'1'}).astype(int))
    assert not libs.duplicated(['stage','sex','rep','condition']).any()
    return libs


def ids(libs, age, replicate, genotype):
    rows=libs[(libs.stage==age)&(libs.rep==replicate)&(libs.condition==genotype)]
    return rows.set_index('sex').loc[list(SEXES),'offset'].to_numpy()


def read_pools(q):
    by_chrom = read(PRIOR/'common.tsv')
    assert list(by_chrom.chrom)==[f'chr{j}' for j in range(1,20)]
    pilot_files = read(PRIOR/'files_pilot.tsv')
    for p in pilot_files.itertuples():
        check(RAW/(p.sample+'.npz'),p.sha256)
    donors = ['ctrl_3139','mut_3391','ctrl_3200','mut_3201']
    assert set(pilot_files['sample'])==set(donors)
    labs=[]; pilots=[]; indices=[]; positions=[]
    for row in by_chrom.itertuples():
        f = RAW/'selected'/(row.chrom+'.npz')
        check(f,row.sha256)
        windows = q[q.chrom==int(row.chrom[3:])]
        with np.load(f) as data:
            pos = data['pos']
            win = pos//500*500
            np.testing.assert_array_equal(win,np.repeat(windows.start.values,windows.n))
            assert np.all(np.diff(pos)>=2)
            v = data['lab']
            assert v.shape==(row.dyads,16,5)
            # Reconstruct integer modified calls and divide in double precision.
            depths = v[:,:,4].astype('i8')
            assert depths.min()>=1 and np.all(depths==v[:,:,4])
            mod = np.rint(v[:,:,0].astype(float)*depths/100).astype('i8')
            assert np.all((mod>=0)&(mod<=depths))
            total = 100*mod/depths
            np.testing.assert_allclose(total,v[:,:,0],atol=5e-6,rtol=0)
            labs.append(np.stack([total,depths],axis=-1))
            indices.append(np.repeat(windows.index.to_numpy(),windows.n))
            positions.append(pos)
            measurements = []
            for sample in donors:
                with np.load(RAW/f'{sample}.npz') as file:
                    counts = file[row.chrom][data['grid']].sum(axis=1,dtype='i8')
                    assert np.all((counts[:,0]>=0)&(counts[:,0]<=counts[:,1]))
                    measurements.append(rates(counts))
            pilots.append(np.stack(measurements,axis=1))
    y=np.concatenate(labs)
    return np.concatenate(indices), np.concatenate(positions), y[:,:,0], y[:,:,1], np.concatenate(pilots)


def rates(counts):
    n=counts[...,1]
    return np.divide(100.*counts[...,0],n,out=np.full(n.shape,np.nan),where=n>0)


def nuclei(index):
    cells = read(PRIOR/'atlas_counts.tsv')
    assert cells.acc.is_unique and cells.cell.is_unique and len(cells)==391
    assert cells['category'].isin(TWELVE).all()
    for row in cells.itertuples():
        file = RAW/'atlas'/(row.acc+'.npz')
        check(file,row.sha256)
        with np.load(file) as obj:
            # Each retained cytosine is encoded as 2 * dyad index + strand.
            j = obj['index'].astype('i8')//2
            a = obj['counts'].astype('i8')
        assert len(j)==row.positions and j[-1]<len(index)
        assert np.count_nonzero(np.diff(j)==0)==row.pairs
        assert np.all((a[:,1]>0)&(a[:,0]>=0)&(a[:,0]<=a[:,1]))
        assert a[:,1].sum()==row.coverage
        yield row,j,a


def pools_by_type(index):
    m=np.zeros((len(index),12,2),dtype='i8')
    for row,j,a in nuclei(index):
        # Repeated dyad indices have strand-specific counts.
        np.add.at(m[:,TWELVE.index(row.category)],j,a)
    return rates(m),m[:,:,1]


def per_window(index,y,take=None):
    if take is None: take=np.ones(len(index),dtype=bool)
    nwin = int(index[-1]+1)
    assert y.ndim==2 and len(take)==len(index)==len(y)
    i=index[take]
    n=np.bincount(i,minlength=nwin)
    ans=np.full((nwin,y.shape[1]),np.nan)
    for k in range(y.shape[1]):
        t=np.bincount(i,weights=y[take,k],minlength=nwin)
        ans[n>0,k]=t[n>0]/n[n>0]
    return n,ans


def check_screens(q,libs,y):
    for s in SCREENS:
        young=ids(libs,"P12",int(s[0]),"control")
        adult=ids(libs,"adult",int(s[1]),"control")
        change=y[:,adult].mean(1)-y[:,young].mean(1)
        mismatched=(change>=20)!=q['gain'+s].to_numpy()
        print('Recalculated gain disagreements at equality',s,mismatched.sum())
        if np.any(np.abs(change[mismatched]-20)>1e-5):
            raise ValueError("Assignment inconsistency away from cutoff")
        assert np.all((change>=20-1e-5)|~q['gain'+s])
    print('Validated assignments for union of original selected windows')


def site_data():
    log_inputs()
    q=arms()
    libs=laboratory()
    index,pos,y,depth,pilot=read_pools(q)
    np.testing.assert_array_equal(np.bincount(index),q.n)
    _,all_lab=per_window(index,y)
    check_screens(q,libs,all_lab)
    return q,libs,index,y,depth,pilot,all_lab


def panels(q,libs,index,y,depth,pilot,atlas,cov):
    outputs=[]; observations=[]; support=[]
    for spec,refs in [('all_lab',[]),('shared7',SEVEN),('shared12',TWELVE)]:
        values = np.column_stack([y,depth,atlas[:,:len(refs)]])
        usable = np.isfinite(values).all(axis=1)
        n,x=per_window(index,values,usable)
        for screen in SCREENS:
            for arm in ['A','B']:
                eligible = (q.arm==arm)&q['gain'+screen]
                use=eligible&(n>0)
                tag=dict(spec=spec,screen=screen,arm=arm)
                support.append(dict(**tag,windows=use.sum(),n_dyads=n[use].sum(),possible_windows=eligible.sum(),
                                    possible_dyads=q.n[eligible].sum()))
                mean=x[use].mean(axis=0)
                for k,name in enumerate(refs):
                    depths=cov[usable&use.values[index],k]
                    assert depths.min()>0
                    outputs.append(dict(**tag,cell=name,mean=mean[32+k],calls=depths.sum(),
                                        one=(depths==1).sum(),two=(depths==2).sum()))
                for age in ['P12','adult']:
                    rep=3-int(screen[age=='adult'])
                    i,j=[ids(libs,age,rep,gt) for gt in ['control','mutant']]
                    for sex,a,b in zip(SEXES,i,j):
                        observations.append(dict(**tag,age=age,rep=rep,sex=sex,
                            control_pool=libs.at[a,'sample_id'],mutant_pool=libs.at[b,'sample_id'],
                            ctrl=mean[a],mut=mean[b],change=mean[b]-mean[a],
                            depth_ctrl=mean[16+a],depth_mut=mean[16+b]))
    save(support,'selected.tsv')
    profiles=save(outputs,'profiles.tsv')
    observed=save(observations,'pools.tsv')
    prior=read(PRIOR/'mature_observed.tsv.gz')
    prior=prior[(prior['half']=='all')&(prior.unit=='windows')&(prior.design=='separate')&
          (prior.restriction=='all')&prior.profile.isin(['all_lab','shared7','shared12'])]
    prior=prior.assign(screen=prior.split.astype(str),spec=prior.profile,
            arm=prior.arm.map({'H3K4me3_RING1B':'A','H3K27ac_loss':'B'}))
    table=prior.set_index(['spec','screen','arm'])
    assert len(table)==24 and table.index.is_unique
    differences=[]
    for z in profiles.itertuples():
        v=table.at[(z.spec,z.screen,z.arm),z.cell]
        differences.append(z.mean-v)
    for z in observed.itertuples():
        stem='adult' if z.age=='adult' else 'young'
        v=table.at[(z.spec,z.screen,z.arm),stem+'_'+z.sex[0].upper()]
        differences.append(z.change-v)
    print('Compared to mature_observed',len(differences),'largest absolute discrepancy',max(np.abs(differences)))
    assert max(np.abs(differences))<1e-5
    return profiles,observed


def per_pair(profiles,observed):
    ref=profiles.pivot(index=['spec','screen','cell'],columns='arm',values='mean')
    ref['d']=ref.A-ref.B
    comparison=[]
    key=['spec','screen','sex','age','rep']
    tab=observed.pivot(index=key,columns='arm',values=['ctrl','mut','change','depth_ctrl','depth_mut'])
    for (spec,s,sex,age,rep),row in tab.iterrows():
        d=row['change'].B-row['change'].A
        rec=dict(spec=spec,screen=s,sex=sex,age=age,rep=rep,
                 ctrl_A=row['ctrl'].A,ctrl_B=row['ctrl'].B,
                 mut_A=row['mut'].A,mut_B=row['mut'].B,
                 delta_A=row['change'].A,delta_B=row['change'].B,
                 B_minus_A=d,depth_ratio=(row['depth_mut'].A/row['depth_ctrl'].A)/
                                        (row['depth_mut'].B/row['depth_ctrl'].B))
        if spec!='all_lab':
            p=ref.loc[spec,s]['d']
            rec.update(span=p.max()-p.min(),high=p.idxmax(),low=p.idxmin(),gap=d-(p.max()-p.min()))
        comparison.append(rec)
    out=save(comparison,'fold_bounds.tsv')
    a=out[out.age=='adult']
    checks=[]
    for spec in ['shared7','shared12']:
        sub=a[a.spec==spec]
        avg=ref.loc[spec].groupby('cell').d.mean()
        r=dict(spec=spec,observed=sub.B_minus_A.mean(),avg_span=np.ptp(avg),span_avg=sub.span.mean(),
               min_gap=sub.gap.min(),avg_gap=sub.gap.mean())
        assert r['span_avg']>=r['avg_span']-1e-8
        checks.append(r)
    print(save(checks,'allowed_variation.tsv'))
    b=a.groupby(['spec','rep','sex']).mean(numeric_only=True)
    print(b[['delta_A','delta_B','B_minus_A','depth_ratio','gap']].round(3))


if __name__=='__main__':
    q,libs,index,y,depth,pilot,all_lab=site_data()
    atlas,cov=pools_by_type(index)
    profiles,observed=panels(q,libs,index,y,depth,pilot,atlas,cov)
    per_pair(profiles,observed)
