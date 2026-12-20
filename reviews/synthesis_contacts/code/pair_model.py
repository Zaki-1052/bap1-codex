# reviews/synthesis_contacts/code/pair_model.py
"""Contact expectations by exact genomic offset and optional per-bin marginals."""
import numpy as np
from scipy.fft import irfft, rfft, next_fast_len


class Diagonals:
    """Fast sums over an upper triangle at each offset. Zero padding avoids wrap-around."""
    def __init__(self,n):
        self.n=n
        self.nfft=next_fast_len(2*n,real=True)

    def product_sums(self,x):
        f=rfft(x,n=self.nfft,axis=0)
        return irfft(f*f.conj(),self.nfft,axis=0)[:self.n]

    def addressable(self,mask):
        z=self.product_sums(mask.astype(float))
        np.testing.assert_allclose(z,np.rint(z),atol=1.e-7,rtol=0)
        return np.rint(z).astype(np.int64)

    def row_sum(self,theta,w):
        # Symmetric off-diagonal count model. Count each contact once for each endpoint.
        assert len(w)==len(theta)==self.n and theta[0]==0
        t=np.zeros(self.nfft)
        t[:self.n]=theta
        t[-(self.n-1):]=theta[-1:0:-1]
        return w*irfft(rfft(t)*rfft(w,n=self.nfft),self.nfft)[:self.n]

    def fit(self,diagonal,row,tolerance=2.e-6,max_iter=5000):
        """Fit expected_ij = theta[abs(i-j)] * w[i]*w[j] to diagonal and arm totals.

        Fit nonnegative counts, including real-valued balanced counts. This defines
        a reference expectation. There is no Poisson p-value or independence claim.
        """
        np.testing.assert_allclose(row.sum(),2*diagonal.sum(),rtol=1.e-10)
        assert np.all(row>=0) and np.all(diagonal>=0) and diagonal[0]==0
        valid=row>0; nonempty=diagonal>0
        if not valid.any():
            assert not nonempty.any()
            return row.copy(),diagonal.copy(),dict(iters=0,worst=0.,total_error=0.)
        w=valid.astype(float)
        for step in range(max_iter):
            # Conditional on w, theta fits every observed diagonal exactly.
            f=self.product_sums(w)
            assert (f[nonempty]>0).all()
            theta=np.divide(diagonal,f,out=np.zeros_like(w),where=nonempty)
            pred=self.row_sum(theta,w)
            if not (pred[valid]>0).all():
                raise ArithmeticError('Non-positive expectation at a measured endpoint')
            correction=row[valid]/pred[valid]
            worst=np.max(np.abs(1-1./correction))
            total_error=np.abs(row-pred).sum()/row.sum()
            if worst<=tolerance and total_error<=1.e-7:
                np.testing.assert_allclose(f*theta,diagonal,rtol=1.e-10,atol=1.e-8)
                return w,theta,dict(iters=step+1,worst=worst,total_error=total_error)
            # Each undirected cell contributes to two endpoints.
            w[valid]*=np.sqrt(correction)
            w[valid]/=w[valid].mean()
        raise ArithmeticError(f'Margin mismatch after {max_iter} updates, max {worst}, L1 {total_error}')


def trans_expected(table,labels,n_a,n_b):
    """Return sum, expectation from uniform contacts, and expectation from observed marginals.

    Rows and columns of table are bin categories. Collapsing exactly identical labels
    first preserves every class total in the product of the full row and column marginals.
    """
    t=table.sum()
    assert np.isfinite(t) and t>0
    obs=((table@labels)*labels).sum(axis=0)
    paired_marginal=(table.sum(axis=1)@labels)*(table.sum(axis=0)@labels)/t
    pairs=(n_a@labels)*(n_b@labels)
    uniform=t*pairs/(n_a.sum()*n_b.sum())
    return obs,uniform,paired_marginal,pairs


def toy_tests():
    """Direct enumeration on small matrices checks all decompositions and zero handling."""
    rng=np.random.default_rng(137137)
    for n in [41,46,155]:
        diag=Diagonals(n)
        panel=(rng.random((n,5))>.4)
        q=diag.addressable(panel)
        for off in range(n):
            expected=(panel[:n-off]&panel[off:]).sum(axis=0)
            np.testing.assert_array_equal(q[off],expected)
        w=rng.uniform(.1,2.,n)
        w[::9]=0
        tt=rng.uniform(.5,3.,n)
        tt[:4]=0
        delta=np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
        for lo,hi in [(4,12),(12,n)]:
            dt=tt*((np.arange(n)>=lo)&(np.arange(n)<hi))
            exact=np.outer(w,w)*dt[delta]
            row=exact.sum(axis=1)
            diagonal=np.asarray([exact.diagonal(k).sum() for k in range(n)])
            np.testing.assert_allclose(diag.row_sum(dt,w),row,atol=1.e-8)
            np.testing.assert_allclose(diag.product_sums(w)*dt,diagonal,atol=1.e-8)
            v,t,log=diag.fit(diagonal,row,tolerance=1.e-8)
            recovered=np.outer(v,v)*t[delta]
            np.testing.assert_allclose(recovered,exact,rtol=1.e-6,atol=1.e-8)
            np.testing.assert_allclose(((exact@panel)*panel).sum(axis=0)/2.,
                                       t@diag.product_sums(panel*v[:,None]),rtol=1.e-6)
        # Raw observations need not come from the product model.
        count=np.triu(rng.poisson(.8,size=(n,n)),4)
        count+=count.T
        count[:,3]=0; count[3,:]=0
        row=count.sum(axis=1)
        diagonal=np.asarray([count.diagonal(k).sum() for k in range(n)])
        v,t,log=diag.fit(diagonal,row,tolerance=1.e-8)
        rec=np.outer(v,v)*t[delta]
        np.testing.assert_allclose(rec.sum(axis=1),row,rtol=2.e-8)
        np.testing.assert_allclose([rec.diagonal(k).sum() for k in range(n)],diagonal,atol=1.e-8)
        # A trans matrix allows different numbers of bins on the two chromosomes.
        m=13
        other=panel[:m]
        a=rng.poisson(.3,size=(n,m))
        uniq,tags=np.unique(panel,axis=0,return_inverse=True)
        k=len(uniq)
        z=np.bincount((tags[:,None]*k+tags[:m][None,:]).ravel(),weights=a.ravel(),minlength=k*k).reshape(k,k)
        results=trans_expected(z,uniq.astype(float),np.bincount(tags,minlength=k),np.bincount(tags[:m],minlength=k))
        for g in range(panel.shape[1]):
            where=np.ix_(panel[:,g],other[:,g])
            expected=[a[where].sum(),a[where].size*a.mean(),
                      np.outer(a.sum(axis=1),a.sum(axis=0))[where].sum()/a.sum(),a[where].size]
            np.testing.assert_allclose([v[g] for v in results],expected,atol=1.e-8)
    print('Dense and sparse synthetic tests passed, including masked bins, exact offsets and endpoint totals.')


if __name__=='__main__':
    toy_tests()
