# investigations/direction/pilot_all.py
"""Estimate a strand-preference coefficient in each Ferguson WGBS pilot.

The principal estimates use measured CpGs with both strands in one donor.
A secondary estimator adds single-strand observations by subtracting a
genotype-specific dyad mean measured by evoC in a disjoint batch.
"""
from paired import *
import pyarrow as pa
import statsmodels.api as sm

pa.set_cpu_count(1)
BASE=['all','ub_gain','ub_other','atac_gain','atac_loss','ac_gain','ac_loss','P20_high','P20_low']
AGE_GROUPS=['gain','loss','stable','gain_both','gain_neither','loss_both','loss_neither',
            'gain_ac_loss','loss_ac_loss','gain_ac','loss_ac']
ROSTER=['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
ADULT=[1,2,2,1]
PAIR={1:[0,3],2:[1,2]}
MODELS=['both_strands','paired_normal','single_adjusted','exactly_one','has_common_pair','one_each']
FEATURES=['offset','A','B','TM','D1','shift_A','shift_TM']
RESPONSE=['pilot','reference7','reference79','pilot_7','pilot_79','control_T','mutant_T',
          'pilot_T','depth','depth_diff','both','single_raw','single_adj7','single_adj79','shifted_coverage']
PRIMARY=['pilot','reference7','reference79','pilot_7','pilot_79']
SIGNALS=['all','both','opposed','Astrong','TMstrong','shift']
PARAMS=['signed','marginal_A','marginal_TM',*FEATURES]
OUTDIR=KEEP/'pilot_all'


def definitions(c):
    meta=read(TAB/f'files_{c}.tsv')
    for f in meta.itertuples():
        assert hash_file(KEEP/(f.sample+'.npz'))==f.sha256
    return list(meta['sample'])


def pile(c,ids,ix):
    a=[]
    for tag in ids:
        with np.load(KEEP/f'{tag}.npz') as g:a.append(g[c][ix])
    z=np.stack(a,axis=1)
    p=z[:,:,:,0].astype(float)
    n=z[:,:,:,1].astype(float)
    assert n.min()>=0 and np.all(p<=n)
    q=np.divide(100.*p,n,out=np.full_like(p,np.nan),where=n>0)
    return q,n


def transform(z,n,ref):
    # Both observed: mean of two residuals recovers the strand difference.
    # Single strand s = plus (+1) or minus (-1): use 2*s*(Y_s - reference).
    # Conditional unbiasedness requires the reference to recover the true
    # dyad mean or balanced missingness with respect to the residual.
    ok=n>0
    assert np.array_equal(ok,np.isfinite(z)) and np.isfinite(ref).all()
    nr=ok.sum(1)
    out=np.divide(2*(np.where(ok[:,0],z[:,0]-ref,0.)-np.where(ok[:,1],z[:,1]-ref,0.)),
        nr,out=np.full(len(n),np.nan),where=nr>0)
    both=nr==2
    np.testing.assert_allclose(out[both],z[both,0]-z[both,1],atol=1.e-8)
    return out


def records(a,d,e,b):
    # Item tuples include mode, activity/trajectory grouping, assignment and 
    # condition. All columns in d are finite except the explicit reference
    # columns when no WGBS coverage is required in the external study.
    assert np.isfinite(a).all() and np.isfinite(d).all() and len(a)==len(d)
    xx=a.T@a
    xy=a.T@d
    packet=np.column_stack([xx,xy])
    # The first signal is reserved for the regressions. The other rows are
    # oriented raw means, separate from the continuous score fits.
    y=np.zeros((len(SIGNALS),len(RESPONSE)+5))
    for j,k in enumerate(SIGNALS):
        flag,sign=e[k]
        ok=flag[b]
        plus=sign[b][ok]
        q=d[ok]
        # Reverse only signed quantities, not the average dyad levels.
        direction=plus[:,None]
        z=q.copy()
        orient=[0,1,2,3,4,9,11,12,13,14]
        z[:,orient]*=direction
        y[j]=np.r_[len(z),np.sum(z[:,0]>1.e-8),np.sum(z[:,0]<-1.e-8),
                  np.sum(abs(z[:,0])<=1.e-8),np.sum(plus>0),z.sum(0)]
    assert y[0,0]==len(a) and y[0,0]==xx[0,0]
    return packet,y


def verify(a,d,b,n):
    assert a.shape[1]==len(FEATURES)
    z=sm.OLS(d[:,0],a).fit()
    np.testing.assert_allclose(z.params,np.linalg.solve(a.T@a,a.T@d[:,0]),atol=1.e-7)
    if n.all():
        np.testing.assert_allclose(d[:,0],b[:,0]-b[:,1],atol=1e-8)
    print('checked independent direct regression',len(a),flush=True)


def calculate(c,frames,ids,ref_ids):
    x,masks,pos,sub,region,code,shift,other=pop.prepare(c,frames)
    # Retain observations, never fill in a missing pilot strand.
    z,depth=pile(c,ids,sub)
    have=(depth>0).any((1,2))
    z=z[have];depth=depth[have]
    grid=sub[have];word=code[have];near=shift[have];units=region[have]
    same=matches(c)[grid]
    h,d=pile(c,ref_ids,grid)
    known=same&(d.min((1,2))>0)
    hg=h.reshape(len(h),2,2,2).mean(2)
    diff=hg[:,:,0]-hg[:,:,1]
    avg=hg.mean(2)
    lab=pop.laboratory(pos,grid,c).reshape(-1,16,5)[:,8:,0].reshape(-1,2,2,2).mean(2)
    design=strand_profiles(word)
    delta=strand_profiles(near)
    X=np.column_stack([np.ones(len(z)),design[:,[0,1,2,6]],delta[:,[0,2]]])
    selectors={k:(flag,sign) for k,flag,sign,_,_ in classes(dict(code=word,shift=near))}
    selectors['all']=np.ones(len(z),bool),np.ones(len(z))
    metadata=[];mat=[];signed=[]
    for j,id0 in enumerate(ids):
        genotype=int(j>=2)
        v=z[:,j];n=depth[:,j]
        batch=ADULT[j]
        control=lab[:,0,2-batch]
        mutant=lab[:,1,2-batch]
        reference=lab[:,genotype,2-batch]
        # Measurement and orientation of coverage on a fixed CpG.
        a=transform(v,n,reference)
        raw=transform(v,n,np.full(len(n),50.))
        b=transform(v,n,np.where(known,avg[:,0],0.))
        e=transform(v,n,np.where(known,avg[:,1],0.))
        both=n.min(1)>0
        anyread=n.max(1)>0
        peer=PAIR[batch][1-genotype]
        assert ADULT[peer]==batch and (peer>=2)!=bool(genotype)
        shared=both&(depth[:,peer].min(1)>0)
        str_depth=n[:,0]-n[:,1]
        mean_p=np.divide(np.nansum(v,axis=1),np.isfinite(v).sum(1),
                            out=np.full(len(v),np.nan),where=anyread)
        Y=np.column_stack([a,diff,a[:,None]-diff,control,mutant,mean_p,n.mean(1),str_depth,both,raw,b,e,
                           (n[:,0]>0).astype(int)-(n[:,1]>0).astype(int)])
        assert Y.shape==(len(v),len(RESPONSE))
        tests=[both,both&known,anyread&known,(~both)&anyread&known,shared,np.all(n==1,axis=1)]
        for mode,ok in zip(MODELS,tests):
            use=Y.copy()
            restricted=mode in ['paired_normal','single_adjusted','exactly_one']
            # Zero is only a matrix placeholder for unavailable external
            # columns. The summary refuses to expose them in those modes.
            if not restricted:use[:,[1,2,3,4,12,13]]=0.
            assert np.isfinite(use[ok]).all()
            ids0=np.flatnonzero(ok)
            if c=='chr19' and j==0 and mode in ['both_strands','single_adjusted']:
                verify(X[ids0],use[ids0],v[ids0],both[ids0])
            for gd in BASE+AGE_GROUPS:
                cases=['00'] if gd in BASE else [s for s in ORDER if int(s[1])!=batch]
                for key in cases:
                    subset=ids0[masks[gd,key][units[ids0]]]
                    if len(subset)==0:continue
                    packet,obs=records(X[subset],use[subset],selectors,subset)
                    metadata.append(dict(chrom=c,sample=id0,batch=batch,genotype=['control','mutant'][genotype],
                                         mode=mode,group=gd,screen=key,n=len(subset),index=len(mat)))
                    mat.append(packet);signed.append(obs)
    return pd.DataFrame(metadata),np.stack(mat),np.stack(signed)


def main():
    OUTDIR.mkdir(exist_ok=True)
    frames=pop.regions()
    ids=definitions('pilot');ref_ids=definitions('WGBS')
    assert ids==ROSTER and ref_ids==['GSM4154655','GSM4154659','GSM4154663','GSM4154667']
    verified=read(R/'investigations/cohorts/results/deep_EM_evoC.tsv').set_index('pilot').loc[ROSTER]
    assert verified.batch.tolist()==ADULT and verified.sex.eq('M').all()
    code={p.name:hash_file(p) for p in [Path(__file__),Path(pop.__file__),DRIVER,HERE/'paired.py',
              TAB/'files_pilot.tsv',TAB/'files_WGBS.tsv',REGISTRY/'tiles.tsv',pub.TAB/'grid.tsv',
              pub.TAB/'profile_hash.tsv',LAB]}
    headers=[];matrices=[];sums=[]
    for c in AUTO:
        t=monotonic();f=OUTDIR/(c+'.npz');log=f.with_suffix('.json');txt=f.with_suffix('.parquet')
        if log.exists():
            info=json.loads(log.read_text())
            assert info['stamp']==code and info['meta']==hash_file(txt) and info['hash']==hash_file(f)
            frame=pd.read_parquet(txt,use_threads=False)
            with np.load(f) as z:mat,signed=z['matrix'],z['signed']
        else:
            frame,mat,signed=calculate(c,frames,ids,ref_ids)
            h=store(f,dict(matrix=mat,signed=signed))
            frame.to_parquet(txt,index=False)
            info=dict(stamp=code,hash=h,meta=hash_file(txt))
            tmp=log.with_suffix('.partial');tmp.write_text(json.dumps(info,indent=2));tmp.replace(log)
        assert np.array_equal(frame['index'],np.arange(len(mat))) and len(frame)==len(signed)
        headers.append(frame.assign(sha256=info['hash'],meta=info['meta']))
        matrices.append(mat);sums.append(signed)
        print(c,len(frame),round(monotonic()-t,1),flush=True)
    header=pd.concat(headers,ignore_index=True)
    header['row']=np.arange(len(header))
    h=store(TAB/'pilot_direction.npz',dict(matrix=np.concatenate(matrices),signed=np.concatenate(sums),
            features=FEATURES,response=RESPONSE,signals=SIGNALS))
    print('combined',h,flush=True)
    write(header,TAB/'pilot_direction.tsv.gz')


if __name__=='__main__':main()
