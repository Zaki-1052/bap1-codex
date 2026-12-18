# investigations/architecture/code/reference_prediction.py
"""Quantify the predictive information from each measured developmental axis."""
from conditional import *

def run():
    d,a,e,M,b=features()
    u=read('public_u10_near.tsv.gz').set_index('idx').loc[d.index]
    changes={'B6':{'CpG':a.mature.to_numpy(),'range':(u.B56-u.B14).to_numpy()},
             'F1':{'CpG':a.h_age.to_numpy(),'range':(u.F56-u.F14).to_numpy()}}
    reference_mean=np.column_stack([d.raw_B14+d.raw_B56,u.B14+u.B56])
    seq=np.column_stack([np.log(d.cpg),np.log(d.groupby('chrom').cpg.transform(lambda x:x.rolling(5,center=True,min_periods=1).mean()))])
    state=np.column_stack([seq,reference_mean,z(seq)**2,z(reference_mean)**2])
    types=np.column_stack([state,*[d['raw_'+t].to_numpy() for t in ['Astm','MLIm','PC2m','Oligm']],
        *[u[t].to_numpy() for t in ['Astm','MLIm','PC2m','Oligm']]])
    baseline=np.column_stack([e[k][field] for k in ['pc','transAB','u10_near','ub','ac','me3'] for field in ['P12avg','base']]+
                            [e[k]['base'] for k in ['atac','RNA_sum','RNA_sub','k36me2','k36me3']])
    early=np.column_stack([e[k][term] for k in ['pc','transAB','u10_near','ac','ub','me3','hmc','mc'] for term in ['P12avg','P13']])
    genetic=np.column_stack([e[k]['adult'] for k in ['pc','transAB','u10_near','ub','ac','me3','atac','RNA_sum','RNA_sub','k36me2','k36me3']])
    baselines={'none':np.zeros((len(d),1)),'state':state,'other_types':types,
               'lab_early':np.column_stack([types,early]),'lab_pooled':np.column_stack([types,baseline]),
               'lab_plus_changes':np.column_stack([types,baseline,genetic])}
    targets={'control_age':e['hmc']['controlAge'],'interaction':e['hmc']['interaction'],
             'adult':e['hmc']['adult'],'adult_mc':e['mc']['adult'],'adult_total':e['total']['adult']}
    rows=[];predictions={}
    for name,value in targets.items():
        ok=np.isfinite(value)
        y=value[ok]
        c=d.chrom.to_numpy()[ok]
        cid=pd.get_dummies(c,dtype=float).to_numpy()
        group=cid.T
        boot=np.random.default_rng(7604).multinomial(19,np.repeat(1/19,19),4000)
        denom=(y-y.mean())**2
        for label,B in baselines.items():
            if label=='lab_early' and name in ['interaction','control_age']:continue
            if label=='lab_plus_changes' and name=='control_age':continue
            for source,X in changes.items():
                if source=='F1' and label not in ('none','state','other_types'):continue
                for method in ['ridge','tree']:
                    if method=='tree' and (name!='adult' or source!='B6' or label not in ('state','other_types','lab_plus_changes')):continue
                    errs={}
                    for con,cols in [('base',[]),('CpG',[X['CpG']]),('range',[X['range']]),('both',list(X.values()))]:
                        features0=np.column_stack([B]+cols)[ok]
                        pred=crosspred(y,features0,c,method,25)
                        if method=='ridge' and source=='B6':
                            v=np.full(len(value),np.nan);v[ok]=pred
                            predictions['__'.join([name,label,con])]=v
                        errs[con]=(pred-y)**2
                    for lo,hi in [('base','CpG'),('base','range'),('base','both'),('CpG','range'),('CpG','both'),('range','both')]:
                        gain=errs[lo]-errs[hi]
                        limits=np.quantile((boot@(group@gain))/(boot@(group@denom)),[.025,.975])
                        rows.append([name,label,source,method,lo,hi,len(y),1-errs[hi].sum()/denom.sum(),
                                     gain.sum()/denom.sum(),*limits,(group@gain>0).sum()])
    t=pd.DataFrame(rows,columns=['target','background','reference','method','before','after','n','q2','gain','lo','hi','positive_chr'])
    write(t,'reference_models.tsv')
    write(pd.DataFrame(predictions,index=d.index).reset_index(),'reference_predictions.tsv.gz')
    print(t.query("target=='adult' and reference=='B6' and method=='ridge'").round(4).to_string(index=False))
if __name__=='__main__':run()
