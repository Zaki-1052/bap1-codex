# investigations/regulatory_dna/screen.py
"""Set up disjoint DNA observations for comparisons at the same normal direction.

Only the screen uses the selection pair. Predicted control profiles for
any position are trained on other chromosomes and on the remaining sex.
"""
from common import *
import sys, json
from time import monotonic
from argparse import ArgumentParser
import pyarrow as pa
import pyarrow.parquet as pq
from itertools import product
from collections import defaultdict

sys.path.insert(0,str(R/'investigations/acquisition'))
import integration as ac
import trajectory as traj
import stratified as bal
import calibrate as calib
import reach

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
KEEP=W/'retained/regulatory_dna'
XFILE=ac.KEEP/'full_panel.parquet'
DIRECTIONS=['gain','loss']
CONTROL0=['p12','adult','p12h','adulth']
SCREEN=['screen_'+k for k in CONTROL0]
PRED=['pred_'+k for k in CONTROL0]
MOMENTS=[k+'2' for k in PRED]+['t_pair','h_pair','p12_joint','adult_joint']
DESIGN=['early','adult','test_sex','direction']
FEATURES=['k4','ring','ac_loss','atac']
SEQUENCE=ac.SEQUENCE
NORM=ac.HE7+ac.HE79+ac.ACTIVE
CONTROL=ac.PRIOR+ac.CONTROL
RESPONSE=['ac12_d','k27_12_d','ub12_d',*ac.CHANGES]
NEEDED=[*SEQUENCE,*NORM,*CONTROL,*RESPONSE,*ac.ATLAS,*ac.REGION]
OBS=[f'{k}_{s}' for k in ['total','hmc','mc'] for s in traj.LABELS]
ALL_FOLDS=list(product(traj.FOLDS,['F','M']))


def load():
    # Check the archived coordinate grid and relevant outputs. Parquet
    # binary hashes may depend on the toolchain and are retained for audit.
    print('acquisition',str(XFILE),hash_file(XFILE),flush=True)
    ids=['chrom','start','n','wide','clean','distal','n5','repeats','external_n',
         'ub_gain','ub_tested','ring_gain','ring_tested','ac_gain','ac_loss','atac_gain','atac_loss']
    cols=[f'{tag}{i}' for i in range(16) for tag in ['total','mc','hmc','cov']]
    groups=[tag+str(e)+str(a) for (e,a) in traj.FOLDS for tag in
          ['gain','loss','total_adult','total_P12','total_interaction']]
    add=[f'{k}_{j}' for k in ['k4','ring','ring_extra','ac','atac'] for j in ['pool','d','c','TMM']]
    add+=[f'{k}_{j}{i}' for k,n in [('k4',2),('ac',3),('atac',2)] for j in ['c','d'] for i in range(n)]
    add+=['flag_'+k for k in ['k4','ring','both','neither','ac_loss','atac']]
    fields=list(dict.fromkeys([*ids,*cols,*groups,*add,*NEEDED]))
    x=pd.read_parquet(XFILE,columns=fields,use_threads=False)
    assert len(x)==131550 and x.wide.all() and x.clean.all()
    assert x.index.equals(pd.RangeIndex(len(x))) and not x.duplicated(['chrom','start']).any()
    core=ac.TAB/'windows.parquet'
    assert hash_file(core)==read(ac.TAB/'panel_files.tsv').query("file=='windows.parquet'").sha256.item()
    data=pd.read_parquet(core,use_threads=False)
    shared=[k for k in data if k in x]
    pd.testing.assert_frame_equal(x[shared],data[shared])
    for key in ['k4','ring','atac']:
        np.testing.assert_array_equal(reach.mark_increase(x,key),x['flag_'+key])
    np.testing.assert_array_equal(x.flag_ac_loss,(x.ac_pool>=10)&(x.ac_d<-.5))
    np.testing.assert_array_equal(x.flag_both,x.flag_k4&x.flag_ring)
    print('checked shared columns',len(shared),x.shape,flush=True)
    return x


def inputs(t,e,a):
    design,_=traj.age_indices(e,a)
    data={}
    for label,k in [('t','total'),('h','hmc'),('n','cov')]:
        x=t[[f'{k}{i}' for i in design]].to_numpy(float).reshape(-1,2,2)
        if k=='cov':
            assert x.min()>0
            x=np.log2(x/t.n.to_numpy()[:,None,None])
        for j,age in enumerate(['p12','adult']):
            name=age+(label if label!='t' else '')
            data['screen_'+name]=x[:,j].mean(1)
            data['apart_'+name]=abs(x[:,j,0]-x[:,j,1])
    return pd.DataFrame(data,index=t.index)


def train(t,screen,idx,kind):
    # The DNA balance target is the expected measured control **in each
    # chromatin group**. Learning the same curve in both groups can leave
    # a mismatch when their reversion from noisy estimates differs.
    columns=[*screen,*['log_n','log_nref','gc','visible'],*['flag_'+k for k in FEATURES]]
    x=pd.concat([screen,t],axis=1)[columns].to_numpy(float)
    ref=t[[f'{k}{j}' for k in ['total','hmc'] for j in idx]].to_numpy(float)
    chrom=pd.Categorical(t.chrom,categories=AUTO).codes
    assert np.isfinite(x).all() and np.isfinite(ref).all() and chrom.min()==0
    return calib.predict(x,ref,chrom,kind)


def key_name(direction,kind,e,a,sex):
    return f'{direction}_{kind}_{e}{a}_{sex}'


def group(x,direction,e,a):
    return x[x[f'{direction}{e}{a}']]


def assignments(x,direction,kind,only=None):
    for (e,a),sex in ALL_FOLDS:
        if only is not None and (e,a,sex) not in only:continue
        t=group(x,direction,e,a)
        design,held=traj.age_indices(e,a)
        measure=held[:,int(sex=='M')]
        derived=held[[0,2],int(sex=='F')]
        assert len(np.unique(np.r_[design,derived,measure]))==10
        y=ac.profile_arms(t,e,a,sex).set_axis(t.index)
        assert np.isfinite(y[OBS].to_numpy()).all()
        screen=inputs(t,e,a)
        diff=screen.screen_adult-screen.screen_p12
        assert (diff>=20 if direction=='gain' else diff<=-20).all()
        extra=screen[SCREEN].copy()
        field=key_name(direction,kind,e,a,sex)
        m=(KEEP/field).with_suffix('.parquet')
        if kind!='none':
            rec=read(TAB/f'calibration_{direction}_{kind}.tsv').set_index('name').loc[field]
            assert rec.sha256==hash_file(m) and rec.held_early==measure[0] and rec.held_adult==measure[2]
            scores=pd.read_parquet(m,use_threads=False)
            assert scores.index.equals(t.index)
            pd.testing.assert_frame_equal(scores[['chrom','start']],t[['chrom','start']])
            extra[PRED]=scores[PRED]
            for v,w in zip(PRED,MOMENTS):extra[w]=extra[v].astype(float)**2
            extra['t_pair']=extra.pred_p12*extra.pred_adult
            extra['h_pair']=extra.pred_p12h*extra.pred_adulth
            extra['p12_joint']=extra.pred_p12*extra.pred_p12h
            extra['adult_joint']=extra.pred_adult*extra.pred_adulth
        meta=dict(early=e,adult=a,test_sex=sex,direction=direction)
        yield meta,pd.concat([t,extra,y[OBS]],axis=1,verify_integrity=True)


def calibrate(direction,kind):
    x=load()
    records=[];progress=[];previous={}
    for (e,a),sex in ALL_FOLDS:
        tag=key_name(direction,kind,e,a,sex)
        t=group(x,direction,e,a)
        design,held=traj.age_indices(e,a)
        measure=held[:,int(sex=='M')]
        derived=held[[0,2],int(sex=='F')]
        assert not np.intersect1d(derived,measure).size
        screen=inputs(t,e,a)
        y=ac.profile_arms(t,e,a,sex).set_axis(t.index)
        test=y[['total_P12_ctrl','total_adult_ctrl','hmc_P12_ctrl','hmc_adult_ctrl']].to_numpy(float)
        if (e,a) not in previous:previous[e,a]=y
        else:
            for var in ['total_adult','total_P12','total_interaction']:
                np.testing.assert_allclose(.5*(previous[e,a][var]+y[var]),t[f'{var}{e}{a}'],atol=1.e-6)
        pred=train(t,screen,derived,kind)
        target=t[['chrom','start']].copy()
        target[PRED]=pred
        f=KEEP/(tag+'.parquet')
        target.to_parquet(f,index=True,compression='zstd')
        pd.testing.assert_frame_equal(pd.read_parquet(f,use_threads=False),target)
        rec=dict(name=tag,selection=','.join(map(str,design)),calibration_early=derived[0],calibration_adult=derived[1],
                 held_early=measure[0],held_adult=measure[2],sex=sex,n=len(t),sha256=hash_file(f),bytes=f.stat().st_size)
        records.append(rec)
        for j,k in enumerate(CONTROL0):
            for lab,sel in [('all',np.ones(len(t),bool)),('both_only',t.flag_both&~t.flag_ac_loss),
                            ('ac_only',t.flag_ac_loss&~t.flag_both)]:
                if sel.sum()==0:continue
                obs=test[sel,j]
                old=screen[SCREEN[j]].to_numpy()[sel]
                fitted=pred[sel,j]
                progress.append(dict(name=tag,target=k,group=lab,n=len(obs),observed=obs.mean(),
                     screen=old.mean(),calibrated=fitted.mean(),mse_unadjusted=((old-obs)**2).mean(),
                     mse_adjusted=((fitted-obs)**2).mean(),min_prediction=fitted.min(),max_prediction=fitted.max()))
        print(rec,flush=True)
    write(pd.DataFrame(records),TAB/f'calibration_{direction}_{kind}.tsv')
    write(pd.DataFrame(progress),TAB/f'prediction_{direction}_{kind}.tsv')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('direction',choices=DIRECTIONS)
    p.add_argument('kind',choices=['quadratic','trees'])
    args=p.parse_args()
    calibrate(args.direction,args.kind)
