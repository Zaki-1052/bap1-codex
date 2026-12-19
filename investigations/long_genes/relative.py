# investigations/long_genes/relative.py
"""Compare covariances of intronic and spliced RNA on a common log scale."""
from components import prepare, BASIC, EXTERNAL, EXTRA, get, residual, TAB, AUTO, write, pd, np, student
from introns import bam_list
import statsmodels.api as sm

ARMS=['intron','junction','exon','salmon']
OUT=['share','total','ac','PC1','enh','gene']
BASIS=BASIC[:4]+EXTERNAL
FIXED=['none','geometry','external','abundance','state']


def controls(frame):
    # Control DNA in the batch opposite to the batch supplying the genotype
    # difference. Each group averages a male and a female control.
    z=get('intervals.tsv.gz').set_index('gid').loc[frame.gid]
    for b,suffix in [(1,''),(2,'-B2')]:
        cols=['evoC-Bap1-ctrl-'+sex+suffix for sex in ['F','M']]
        for k in ['mc','hmc']:
            f='C'+str(b)+'_'+k
            a=z[[lab+'_'+k for lab in cols]].to_numpy().mean(1)*100
            frame[f]=a;frame[f+'2']=a**2
        frame['C'+str(b)+'_both']=frame[f'C{b}_mc']*frame[f'C{b}_hmc']


def specs(frame,array):
    for k,cols in [('none',[]),('geometry',BASIC[:4]),('external',BASIS),('abundance',BASIC+EXTERNAL),
                   ('state',BASIC+EXTERNAL+EXTRA)]:
        yield k,cols,[(q,array[q].mean(1)) for q in OUT]
    for b in [1,2]:
        ids=[b-1,b+1]
        cols=BASIS+[k for k in frame.columns if k.startswith(f'C{3-b}_')]
        assert len(cols)==len(BASIS)+5
        yield f'B{b}_hold',cols,[(q,array[q][:,ids].mean(1)) for q in OUT[:2]]


def assess(data,values,base,mask):
    a=residual(data[mask],base[mask])
    sd=a.std(0)
    assert np.isfinite(sd).all() and sd.min()>0
    w=a/(sd*len(a))
    assert np.abs(w.sum(0)).max()<1.e-8
    # Equal gene weights, covariance with one SD of the residual predictor.
    result=np.einsum('ni,njk->ijk',w,values[mask],optimize=True)
    assert np.isfinite(result).all()
    return result,sd


def run():
    frame,raw,diff,size=prepare()
    controls(frame)
    libraries=bam_list()
    ctrl=libraries.condition.eq('ctrl').to_numpy()
    metadata=pd.get_dummies(libraries.age_days,dtype='i4').to_numpy()
    design=np.column_stack([~ctrl,metadata])
    rows=[];details=[]
    for kind,cut,offset in [('main',10,.5),('main',25,.5),('main',50,.5),('all_positive',10,0.),
                           ('offset2',10,2.),('common_splice',10,.5),('plain',10,.5),('no_blacklist',10,.5)]:
        columns=['plain' if kind=='plain' else 'intron','universal' if kind=='common_splice' else 'junction','exon','salmon']
        mask=frame.panel.eq('other').to_numpy()
        for key in columns:
            mask&=raw[key].mean(1)>=cut
            if offset==0:mask&=raw[key].min(1)>0
        if kind=='no_blacklist':mask&=~frame.artifact.to_numpy()
        values=[]
        for key in columns:
            a=raw[key].astype(float)
            if offset==0:a=np.where(a>0,a,np.nan)
            values.append(np.log2(a+offset)-(0 if key=='salmon' else np.log2(size)))
        vals=np.stack(values,axis=1)
        # Construct log ratios at the level of each individual library.
        vals=np.concatenate([vals,vals[:,[0]]-vals[:,1:]],axis=1)
        metrics=ARMS+['intron_minus_'+k for k in ARMS[1:]]
        for control,features,targets in specs(frame,diff):
            if kind!='main' and control not in ['none','external','abundance']:continue
            if cut!=10 and control not in ['none','external','abundance']:continue
            data=np.stack([x for _,x in targets],axis=1)
            cov=frame[features].to_numpy(float)
            ok=mask&np.isfinite(cov).all(1)
            assert np.isfinite(vals[ok]).all() and np.isfinite(data[ok]).all()
            out,sds=assess(data,vals,cov,ok)
            delta=out[:,:,~ctrl].mean(2)-out[:,:,ctrl].mean(2)
            np.testing.assert_allclose(delta[:,4:],delta[:,[0]]-delta[:,1:4],atol=1.e-10)
            deleted=[]
            for chrom in AUTO:
                y,_=assess(data,vals,cov,ok&frame.chrom.ne(chrom).to_numpy())
                deleted.append(y[:,:,~ctrl].mean(2)-y[:,:,ctrl].mean(2))
            margin=student.ppf(.975,18)*np.sqrt(18)*np.std(deleted,axis=0)
            for i,(target,_) in enumerate(targets):
                for j,name in enumerate(metrics):
                    co=sm.OLS(out[i,j],design).fit()
                    assert co.df_resid==8 and np.isclose(co.params[0],delta[i,j])
                    meta=dict(kind=kind,cut=cut,offset=offset,control=control,target=target,metric=name)
                    leave=(out[i,j,~ctrl]-out[i,j,ctrl])
                    rows.append(dict(**meta,n=int(ok.sum()),sd=sds[i],delta=co.params[0],lo=co.conf_int()[0,0],hi=co.conf_int()[0,1],
                                genomic_lo=delta[i,j]-margin[i,j],genomic_hi=delta[i,j]+margin[i,j],
                                min_pair=leave.min(),max_pair=leave.max(),n_pos=int((leave>0).sum())))
                    for lab,score in zip(libraries.public_name,out[i,j]):details.append(dict(**meta,sample=lab,score=score))
        print(kind,cut,offset,mask.sum(),flush=True)
    stats=pd.DataFrame(rows)
    write(stats,TAB/'relative_effects.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(details),TAB/'relative_libraries.tsv.gz',float_format='%.12g')
    print(stats.query("target=='share' and metric=='intron_minus_junction'").round(4).to_string(index=False))
    print(stats.query("kind=='main' and cut==10 and control=='none'").pivot(index='target',columns='metric',values='delta').round(4).to_string())


if __name__=='__main__':run()
