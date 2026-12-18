# investigations/progression/holdout.py
"""Predict late differences at held-out chromosomes in a different batch of DNA libraries."""
from data import *
from scipy.stats import t as student
import argparse

# A pool is a single observed sample. Control and mutant receive equal weight.
def positions(f,mother):
    # Slots in each cohort are female1, female2, male1, male2.
    return np.array([f,2+mother],int)


def halves():
    # Four early sex-balanced control partitions, and four separate mutant partitions.
    for b in [0,1]:
        for i,key in enumerate(product([0,1],repeat=4)):
            ca=positions(b,b)
            yc=positions(key[0],key[1])
            ym=positions(key[2],key[3])
            select=[yc,ym,ca,ca]
            yield b+1,i,select


def transform(select):
    x=np.zeros((4,16))
    for j,k in enumerate(select):x[j,j*4+k]=.5
    other=np.repeat(np.eye(4),4,axis=1)*.5-x
    assert np.allclose(other+x,np.repeat(np.eye(4)*.5,4,axis=1))
    assert (x*other==0).all()
    return x,other


def specifications():
    return dict(maturation=['D'],through_zero=['D'],earlier=['g'],joint=['D','g'],joint_independent=['D','g_sep'],
                level=['A'],young=['Y'],both_levels=['A','Y'],both_plus=['A','Y','g_sep'],
                chemistry=['A','A2'],chemistry_quadratic=['A','A2','A_sq','A2_sq','AA2'],
                chemistry_dev=['A','A2','D','D2'],
                chemistry_plus=['A','A2','D','D2','g_sep','g2_sep'],
                chemistry_plus_no_dev=['A','A2','g_sep','g2_sep'],
                sum_and_share_dev=['D','D2'],preexisting=['g_sep','g2_sep'])


def estimate(y,z,chrom,cohort,metric,save):
    # One array x per pool partition, sufficient statistics for 19 independent
    # held-out chromosome predictions. z is an alternate measured component.
    y=np.asarray(y,float)
    z=np.asarray(z,float)
    ids=[np.flatnonzero(chrom==c) for c in AUTO]
    assert len([v for v in ids if len(v)])>=15 and np.isfinite(y).all() and np.isfinite(z).all()
    n=len(y)
    ci=np.array([int(x[3:])-1 for x in chrom])
    phenotypes=specifications()
    rows=[];weights=[];placebos=[];changes=[]
    prediction_items=['maturation','joint_independent','chemistry','chemistry_dev','chemistry_plus']
    by_batch={}
    for train,k,indices in halves():
        a,b=transform(indices)
        yc,ym,ac,am=(y@a.T).T
        yc2,ym2,ac2,am2=(y@b.T).T
        zz=z@a.T
        zt=z@b.T
        features=dict(constant=np.ones(n),D=ac-yc,g=ym-yc,g_sep=ym2-yc2,A=ac,Y=yc,A2=zz[:,2],
                      D2=zz[:,2]-zz[:,0],g2_sep=zt[:,1]-zt[:,0],
                      A_sq=ac**2,A2_sq=zz[:,2]**2,AA2=ac*zz[:,2])
        target=am2-ac2
        train_g=am-ac
        info=dict(panel=cohort,metric=metric,test_batch=3-train,early_split=k,n=n)
        names=list(features)
        p=len(names)
        # Append the control-only shift as a negative prediction target.
        arr=np.column_stack([*features.values(),train_g,ac2-ac,target])
        xtx=np.stack([arr[j].T@arr[j] for j in ids])
        fit=xtx.sum(axis=0)[None,:,:]-xtx
        denom=((target-target.mean())**2).sum()
        object_predictions={}
        for name,cols in phenotypes.items():
            use=cols if name=='through_zero' else ['constant',*cols]
            idx=[names.index(q) for q in use]
            # Solve ordinary LS independently on each set of 18 chromosomes.
            xx=fit[:,idx][:,:,idx]
            xy=fit[:,idx][:,:,[p,p+1]]
            beta=np.linalg.solve(xx,xy)
            offset=beta[:,0,0].mean() if name!='through_zero' else 0
            # The leading dimension indexes the chromosome being tested.
            pred=np.zeros((n,2))
            parts=arr[:,idx]
            for j,ix in enumerate(ids):pred[ix]=parts[ix]@beta[j]
            if k==0 and name in ['joint_independent','chemistry_quadratic']:
                reg=chrom!='chr9'
                ref=np.linalg.lstsq(arr[reg][:,idx],arr[reg,p:p+2],rcond=None)[0]
                np.testing.assert_allclose(pred[~reg],arr[~reg][:,idx]@ref,rtol=1.e-6,atol=1.e-6)
            values=pred[:,0]
            loss=(values-target)**2
            control=pred[:,1]
            centered=np.mean(((values-values.mean())-(target-target.mean()))**2)
            ctl_centered=np.mean(((control-control.mean())-(target-target.mean()))**2)
            rows.append(dict(**info,model=name,q2=1.-loss.sum()/denom,center_q2=1.-centered/target.var(),
                    rms=np.sqrt(loss.mean()),observed_mean=target.mean(),observed_sd=target.std(),
                    predicted_mean=values.mean(),predicted_sd=values.std(),r=np.corrcoef(values,target)[0,1],
                    offset=offset))
            for j,feature in enumerate(use):
                weights.append(dict(**info,model=name,feature=feature,mean=beta[:,j,0].mean(),
                            low=beta[:,j,0].min(),high=beta[:,j,0].max()))
            if name in ['maturation','chemistry','chemistry_quadratic','chemistry_dev']:
                placebos.append(dict(**info,model=name,control_shift=(ac2-ac).mean(),observed=target.mean(),
                    control_q2=1.-np.sum((control-target)**2)/denom,control_center_q2=1.-ctl_centered/target.var(),
                    flipped_q2=1.-np.sum((-control-target)**2)/denom,predicted_sd=control.std(),
                    expected_q2=1.-loss.sum()/denom,r=np.corrcoef(control,target)[0,1]))
            object_predictions[name]=values
            if name in prediction_items and save:
                by_batch.setdefault((3-train,name),np.zeros(n))
                by_batch[(3-train,name)]+=values/16
        # Position of the gene set is not refit when computing chromosome sensitivity.
        for old,new in [('maturation','joint_independent'),('joint','joint_independent'),('level','both_levels'),
                        ('both_levels','both_plus'),('chemistry','chemistry_dev'),('chemistry_dev','chemistry_plus'),
                        ('chemistry_plus_no_dev','chemistry_plus'),('sum_and_share_dev','chemistry_dev'),
                        ('level','maturation'),('chemistry','joint_independent')]:
            change=(object_predictions[old]-target)**2-(object_predictions[new]-target)**2
            vals=np.bincount(ci,weights=change,minlength=19)
            changes.append(dict(**info,old=old,new=new,gain=change.sum()/denom,positive=np.sum(vals>0),
                       **{f'numerator_{i+1}':v/denom for i,v in enumerate(vals)}))
        if save and not k:by_batch[(3-train,'observed')]=target
    return pd.DataFrame(rows),pd.DataFrame(weights),pd.DataFrame(placebos),pd.DataFrame(changes),by_batch


def run(tag,store,f):
    t,m=inputs(tag)
    for name,mask in populations(tag,t):
        if name not in ['grid','genes','long','genes_single','genes_100','genes_short','ub_gain','ring_gain']:continue
        q=t[mask].reset_index(drop=True)
        y=m[mask]
        for label,z,ok in measures(y):
            print('run',tag,name,label,len(z),flush=True)
            # The companion to M is H and vice versa. For S use H, so both
            # components can be recovered linearly. For share use S.
            other={'mc':1,'hmc':0,'total':1,'share':None}[label]
            w=y[ok,:,other] if other is not None else y[ok].sum(axis=-1)
            keep=q.loc[ok].reset_index(drop=True)
            save=name in ['genes','long','grid'] and label in ['share','total','hmc']
            outputs=estimate(z,w,keep.chrom.to_numpy(),name,label,save)
            for k,a in zip(['accuracy','coefficients','controls','increments'],outputs[:4]):store[k].append(a)
            if save:
                p=pd.DataFrame({f'B{k}_{var}':row for (k,var),row in outputs[-1].items()})
                write(pd.concat([keep[['id','chrom']],p],axis=1),TAB/f'{name}_{label}_holdout.tsv.gz',float_format='%.7g')
        for k,items in store.items():
            out=pd.concat(items,ignore_index=True)
            write(out,TAB/f'{f}_{k}.tsv.gz',float_format='%.9g')
    return store


def main():
    for tag in ['long','genes','grid','ub','ring']:
        d={x:[] for x in ['accuracy','coefficients','controls','increments']}
        run(tag,d,'test_'+tag)
        tab=pd.concat(d['accuracy'],ignore_index=True)
        print(tab.groupby(['panel','metric','model']).q2.mean().unstack().round(3).to_string(),flush=True)
    for k in ['accuracy','coefficients','controls','increments']:
        x=pd.concat([read(TAB/f'test_{tag}_{k}.tsv.gz') for tag in ['long','genes','grid','ub','ring']])
        cols=['panel','metric','test_batch']
        if k=='increments':cols+=['old','new']
        else:cols+=['model']
        if k=='coefficients':cols+=['feature']
        out=x.groupby(cols,as_index=False).mean(numeric_only=True).drop(columns=['early_split'])
        write(out,TAB/f'holdout_{k}.tsv',float_format='%.9g')
if __name__=='__main__':main()
