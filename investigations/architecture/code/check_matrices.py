# investigations/architecture/code/check_matrices.py
"""Verify the IPF model independently and check contact reconstruction."""
from contact import *
from scipy.optimize import least_squares

def run():
    # Synthetic unit tests with known row and block effects. A Poisson
    # multiplicative model is saturated in neither of these examples.
    rng=np.random.default_rng(321)
    rows=[]
    for n in (19,40):
        i,j=np.triu_indices(n,k=1)
        s=np.zeros(len(i),dtype=int) if n==19 else np.minimum((j-i)//5,6)
        A=np.column_stack([np.eye(n)[i]+np.eye(n)[j],np.eye(s.max()+1)[s]])
        rate=np.exp(rng.uniform(-.5,.5,A.shape[1])@A.T)*30
        for ver,y in [('exact',rate),('poisson',rng.poisson(rate))]:
            v,diag=normalize(i,j,s,y,n,tol=1.e-10)
            expected=y/(1+v)
            # Solve independent moment conditions for the log-linear fit.
            X=A[:,1:]
            out=least_squares(lambda b:X.T@(np.exp(X@b)-y),
                np.r_[np.zeros(n-1),np.ones(s.max()+1)*np.log(30)],
                jac=lambda b:(X.T*np.exp(X@b))@X)
            assert out.success
            error=np.max(np.abs(expected-np.exp(X@out.x)))
            assert error<1.e-6
            rows.append([ver,n,len(y),diag[0],diag[1],error])
    write(pd.DataFrame(rows,columns=['case','bins','pairs','steps','relative_margin_error','max_count_error']),'ipf_test.tsv')
    print(rows)
    d,b=load()
    for ch in ('near','ultra','trans'):
        i,j,s,ids,code=edges(d,ch)
        x=packed(LIB[0])
        X=full(x)
        np.testing.assert_array_equal(X[d.index.to_numpy()[i],d.index.to_numpy()[j]],x[ids])
        ans,qc=normalize(i,j,s,x[ids],len(d))
        print(ch,len(i),np.unique(s).size,qc)
        assert np.isfinite(ans).all()
if __name__=='__main__':run()
