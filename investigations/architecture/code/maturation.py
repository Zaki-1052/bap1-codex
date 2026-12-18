# investigations/architecture/code/maturation.py
"""Do independent granule-cell trajectories explain the same genomic changes?"""
from profiles import *
from statistics3d import *

def load():
    d=read('reference.tsv.gz').set_index('idx')
    d=d[d.valid].copy()
    l=read('lab_profiles.tsv.gz').set_index('idx').loc[d.index]
    y={k.removesuffix('_'+LIB[0]):l[[k.removesuffix(LIB[0])+s for s in LIB]].to_numpy() for k in l if k.endswith(LIB[0])}
    return d,y
def covariates(d):
    a=axes(d)
    # Midpoint adjustment is symmetric in the two reference ages.
    c=pd.get_dummies(d.chrom,drop_first=True,dtype=float).to_numpy()
    seq=z(d.cpg.to_numpy())
    nei=z(d.groupby('chrom').cpg.transform(lambda x:x.rolling(5,center=True,min_periods=1).mean()).to_numpy())
    base=z((d.raw_B14+d.raw_B56).to_numpy())
    seqZ=np.column_stack([c,seq,seq**2,nei,nei**2])
    fullZ=np.column_stack([seqZ,base,base**2])
    comp=z(a[['MLI','Ast','PC2','Olig']].to_numpy())
    return {'none':None,'seq':seqZ,'base':fullZ,'comp':np.column_stack([fullZ,comp]),
            'compOnly':comp,'chr':c,'naive56':np.column_stack([seqZ,z(d.raw_B56.to_numpy())]),
            'naive14':np.column_stack([seqZ,z(d.raw_B14.to_numpy())])}
def score(y):
    d,b=load()
    a=axes(d)
    cov=covariates(d)
    tables=[];lib=[]
    def test(target,pred,mode,k,x,m,Z=None,boot=False):
        t,s=projections(x,m,d.chrom.to_numpy(),Z,boot)
        info=dict(score=target,predictor=pred,mode=mode,covariates=k)
        tables.append(t.assign(**info))
        lib.append(info|dict(zip(LIB,s)))
    for target,m in b.items():
        for key,Z in cov.items():
            test(target,'mature','raw',key,a.mature.to_numpy(),m,Z,boot=key in ['none','comp','base'])
        if target in ('pc','transAB','raw_color','raw_all','balanced_all','balanced_trans','balanced_ultra','balanced_near'):
            for pred in a:
                if pred=='mature':continue
                test(target,pred,'raw','none',a[pred].to_numpy(),m)
            for key in ('none','comp'):
                test(target,'mature','z',key,axes(d,'z').mature.to_numpy(),z(m),cov[key],True)
                test(target,'mature','rank',key,z(rankdata(d.raw_B56))-z(rankdata(d.raw_B14)),
                     z(rankdata(m,axis=0)),cov[key])
    df=pd.concat(tables,ignore_index=True)
    write(df,'projections.tsv')
    write(pd.DataFrame(lib),'library_projections.tsv')
    write(a.corr().reset_index(),'axis_correlations.tsv')
    pairs=[]
    for key,m in b.items():
        for mode,M in [('raw',m),('z',z(m))]:
            for k,delta in effects(M).items():
                for target in ('pc','transAB','raw_color'):
                    r=effects(b[target] if mode=='raw' else z(b[target]))[k]
                    pairs.append((key,target,k,mode,np.mean(z(r)*z(delta)),rho(r,delta)))
    write(pd.DataFrame(pairs,columns=['score','target','contrast','mode','r','rho']),'measurement_agreement.tsv')
    print(df.query("score in ['raw_color','pc','transAB'] & covariates in ['none','comp'] & mode=='raw' & predictor=='mature'").iloc[:,[0,2,3,7,10,11,14,-4,-1]].to_string(index=False))
    depth=read('lab_depth.tsv').set_index('sample').loc[LIB]
    rows=[]
    for signal in ('ultra','trans','ultra_all','long_cis'):
        val={'ultra':depth.ultra,'trans':1-depth.cis/depth['all'],'ultra_all':depth.aut_10mb/depth['all'],
             'long_cis':depth.aut_10mb/depth.aut_cis}[signal].to_numpy()
        for k,c in CON.items():
            rows.append(dict(signal=signal,contrast=k,perm=exact(val,k),**welch(np.split(val,4),c)))
    write(pd.DataFrame(rows),'depth_effects.tsv')
def decompose():
    d,b=load()
    a=axes(d).mature.to_numpy()
    out=[]
    for form in ['balanced','raw']:
        # Bilinear identity partitions the three channels into within-channel
        # partner-density shifts and changes in the share of each channel.
        mats={}
        for key in ('near','ultra','trans'):
            v=b[form+'_'+key]; w=b[form+'_w_'+key]
            m=v.mean(axis=1,keepdims=True); p=w.mean(axis=1,keepdims=True)
            mats[key+'_within']=(v-m)*p
            mats[key+'_weight']=(w-p)*(m-8000)
            mats[key+'_cross']=(v-m)*(w-p)
        for k in ['within','weight','cross']:
            mats[k]=sum(mats[ch+'_'+k] for ch in ('near','ultra','trans'))
        mats['total']=b[form+'_all']
        np.testing.assert_allclose(residual(mats['total'],None)-residual(mats['total'],None).mean(1,keepdims=True),
            sum((residual(mats[k],None)-residual(mats[k],None).mean(1,keepdims=True)) for k in ['within','weight','cross']),atol=2e-5)
        for name,y in mats.items():
            df,_=projections(a,y,d.chrom.to_numpy(),boot=True)
            out.append(df.assign(form=form,component=name))
    write(pd.concat(out),'decomposition.tsv')
if __name__=='__main__':
    score(None)
    decompose()
