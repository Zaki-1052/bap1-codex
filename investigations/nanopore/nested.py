# investigations/nanopore/nested.py
"""Do matched directional associations persist within short sequence contexts?"""
from time import monotonic
from scipy.stats import t as student
from data import np,pd,read,write,TAB,profiles,LABELS
from design import MICE,predictor,measurements,safe_ratio
from regions import SPLITS
import tails

Y=['T','M','H','fail','nocall','different','deletion','depth']
X=['A','B','TM','D1']
METHODS=['unadjusted_flanks','fixed4','fixed4_outer','fixed6','fixed6_outer']
ARMS=['gain','loss','gain_minus_loss']


def by_context(d,j,split):
    gain=d['groups']['gain',split]
    loss=d['groups']['loss',split]
    sel=(gain|loss)&(d['chrom']>=5)
    code=d['words'][sel].astype('i4')
    arm=loss[sel].astype('i4')
    ref=measurements(d['mouse'][sel,1-j]).mean(1)
    decile=np.clip(np.floor(np.round(ref[:,[0,2]]*10,10)).astype('i4'),0,9)
    cell=code+4096*(decile[:,0]*10+decile[:,1])
    # Cells absent from one arm in the full sample cannot contribute to any chromosome omission.
    both=(np.bincount(cell[arm==0],minlength=409600)>0)&(np.bincount(cell[arm==1],minlength=409600)>0)
    take=both[cell]
    labels,inv=np.unique(cell[take],return_inverse=True)
    chrom=d['chrom'][sel][take]
    a=measurements(d['mouse'][sel,j][take])
    gap=(a[:,0]-a[:,1])[:,[0,1,2,5,6,7,8,4]]
    gap[:,:-1]*=100
    ix=inv*2+arm[take]
    def sums(k,v):
        n=len(labels)*2
        columns=[np.bincount(k,minlength=n)]
        columns.extend(np.bincount(k,weights=q,minlength=n) for q in v.T)
        return np.column_stack(columns).reshape(-1,2,len(Y)+1)
    full=sums(ix,gap)
    words=labels%4096
    for c in [0,*range(5,20)]:
        if c:
            omit=chrom==c
            m=full-sums(ix[omit],gap[omit])
        else:m=full
        w=m[:,:,0].min(1)
        mean=safe_ratio(m[:,:,1:],m[:,:,0,None])
        totals=np.column_stack([np.bincount(words,weights=col*w,minlength=4096)
                               for col in mean.reshape(len(mean),-1).T])
        count=np.bincount(words,weights=w,minlength=4096)
        vals=safe_ratio(totals,count[:,None]).reshape(4096,2,len(Y))
        yield c,count,np.concatenate([vals,vals[:,0:1]-vals[:,1:2]],axis=1)


def matrices(profile):
    words=profile[0]
    x=predictor(profile,np.arange(4096),'strand')[:,[LABELS.index(k) for k in X]]
    def encode(offset):
        return np.unique([s[offset:8-offset] for s in words],return_inverse=True)[1]
    inner={4:encode(2),6:encode(1)}
    # Pair identity captures any main effect of the two bases, including G-versus-C skew.
    outer={i:pd.get_dummies(pd.Series([s[i]+s[7-i] for s in words]),drop_first=True,dtype=float).values
           for i in [0,1]}
    for label in METHODS:
        k=6 if '6' in label else 4
        terms=X[:2] if k==6 else X
        base=x[:,:len(terms)]
        if 'outer' in label:
            add=np.column_stack([outer[j] for j in range(1 if k==6 else 2)])
            base=np.column_stack([base,add])
        group=None if label=='unadjusted_flanks' else inner[k]
        yield label,terms,base,group


def evaluate(weight,outcomes,models):
    y=outcomes.reshape(4096,-1)
    raw={}
    for label,terms,x,group in models:
        if group is None:z=x
        else:
            n=np.bincount(group,weights=weight)
            s=np.column_stack([np.bincount(group,weights=weight*field) for field in x.T])
            z=x-safe_ratio(s,n[:,None])[group]
        gram=(z.T*weight)@z
        cross=(z.T*weight)@y
        condition=np.linalg.cond(gram)
        assert condition<1.e5,(label,condition)
        beta=np.linalg.solve(gram,cross).reshape(len(gram),3,len(Y))
        assert np.max(np.abs(beta[:,0]-beta[:,1]-beta[:,2]))<1.e-8
        # The reciprocal diagonal of the inverse Gram is the remaining sum of squares after all covariates.
        information=1./np.diag(np.linalg.inv(gram))
        for k,tag in enumerate(terms):
            if label=='unadjusted_flanks':raw[tag]=information[k]
            for a,arm in enumerate(ARMS):
                yield dict(model=label,variable=tag,arm=arm,condition=condition,
                           retained=information[k]/raw[tag],**dict(zip(Y,beta[k,a])))


def main():
    profile=profiles()
    models=list(matrices(profile))
    source=tails.get()
    rows=[]
    for j,sample in enumerate(MICE):
        for key in SPLITS:
            start=monotonic()
            for c,w,y in by_context(source,j,key):
                z=evaluate(w,y,models)
                rows.extend(dict(sample=sample,split=key,omit=c,**obs) for obs in z)
            print(sample,key,len(rows),round(monotonic()-start,2),flush=True)
    raw=pd.DataFrame(rows)
    write(raw,TAB/'nested_omissions.tsv.gz',float_format='%.12g')
    prior=read(TAB/'balance_omissions.tsv.gz',dtype={'split':str})
    p=prior[(prior.panel=='reserved')&(prior.method=='other10')].set_index(['sample','split','omit','arm'])
    for x in raw[(raw.model=='unadjusted_flanks')&(raw.arm!='gain_minus_loss')].itertuples():
        row=p.loc[(x.sample,x.split,x.omit,x.arm)]
        for outcome in ['T','M','H','fail']:
            np.testing.assert_allclose(row['adjusted_'+x.variable+'_'+outcome],getattr(x,outcome),atol=1.e-8)
    print('all primary adjusted fits and omissions match the separate calculation')
    report=[]
    for (model,variable,arm),d in raw.groupby(['model','variable','arm']):
        idx=pd.MultiIndex.from_product([MICE,SPLITS,[0,*range(5,20)]])
        a=d.set_index(['sample','split','omit']).reindex(idx)
        assert a.notna().all().all()
        fields=['retained',*Y]
        v=a[fields].values.reshape(2,4,16,len(fields)).mean(1)
        b=v.mean(0)
        half=student.ppf(.975,14)*np.sqrt(14./15*np.sum((b[1:]-b[1:].mean(0))**2,axis=0))
        for j,name in enumerate(fields):
            report.append(dict(model=model,variable=variable,arm=arm,outcome=name,
                               value=b[0,j],lo=b[0,j]-half[j],hi=b[0,j]+half[j],
                               CBM2=v[0,0,j],CBM3=v[1,0,j]))
    out=pd.DataFrame(report)
    write(out,TAB/'nested.tsv',float_format='%.10g')
    print(out[(out.arm=='gain_minus_loss')].pivot(index=['model','variable'],columns='outcome',values='value').round(3).to_string())


if __name__=='__main__':main()
