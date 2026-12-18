# investigations/architecture/code/same_measures.py
"""Score exact matched sets and profile changes in every raw external map."""
from range_test import *
def run():
    d,b=load()
    matched=read('matched.tsv.gz').query("form=='mid'")
    valid=np.zeros(N,bool)
    valid[d.index]=True
    ex={}
    names=EXTERNAL+LIB+CHD
    ref=axes(d).mature.to_numpy()
    for lab in names:
        mat=full(packed(lab))
        # The external comparison consistently omits sex chromosomes and missing
        # subregions since the Chd4 acquisition retained only autosomal pairs.
        v=matrix_scores(mat,valid)
        f={k:v[k] for k in ('all','near','ultra','trans')}
        for k,h in [('u10_near','near'),('u10_trans','trans')]:
            f[k]=np.log2(v['w_ultra']/v['w_'+h])
        f['share']=100*v['w_ultra']
        assert np.isfinite(np.array(list(f.values()))).all()
        ex[lab]=pd.DataFrame(f,index=d.index)
        if lab in LIB:
            np.testing.assert_allclose(v['all'],b['raw_all'][:,LIB.index(lab)],rtol=1e-8)
    scores=[];observations=[]
    for m in ex[names[0]]:
        X=pd.DataFrame({s:ex[s][m] for s in names},index=d.index)
        write(X.reset_index(),'public_'+m+'.tsv.gz')
        gain=X.loc[matched.gain_idx].to_numpy()
        loss=X.loc[matched.loss_idx].to_numpy()
        diff=gain-loss
        for j,label in enumerate(names):
            observations.append([m,label,gain[:,j].mean(),loss[:,j].mean(),diff[:,j].mean(),slope(z(ref),X[label].to_numpy())])
        control=X['B56']-X['B14']
        for cond in ['lab','Chd4']:
            group=LIB if cond=='lab' else CHD
            contrasts=CON if cond=='lab' else {'Chd4':np.array([-1,1])}
            Y=X[group].to_numpy()
            D=(X.loc[matched.gain_idx,group].to_numpy()-X.loc[matched.loss_idx,group].to_numpy()).mean(axis=0)
            for k,c in contrasts.items():
                dm=Y.reshape(len(Y),len(c),3).mean(2)@c
                for axis,refx in [('same',control.to_numpy()),('CpGs',z(ref))]:
                    proj=slope(refx,Y)
                    stats=welch(np.split(proj,len(c)),c)
                    scores.append(dict(metric=m,contrast=k,predictor=axis,r=np.mean(z(refx)*z(dm)),**stats))
                scores.append(dict(metric=m,contrast=k,predictor='matched',r=None,**welch(np.split(D,len(c)),c)))
    out=pd.DataFrame(observations,columns=['metric','label','gain','loss','diff','per_sd'])
    write(out,'public_contrasts.tsv')
    write(pd.DataFrame(scores),'public_effects.tsv')
    print(out.pivot(index='label',columns='metric',values='diff').round(4).to_string())
if __name__=='__main__':run()
