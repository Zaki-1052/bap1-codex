# investigations/polycomb/code/conway_matrix.py
"""Read the deposited mouse ESC data in independent units and quantify calibration diagnostics."""
from conway_counts import *
from scipy.stats import rankdata,spearmanr
from scipy.stats import t as student
from scipy.stats import median_abs_deviation
from anchors import HOLDOUT

def controls(phase):
    if PROFILE!='full':
        raise ValueError('All cross-genotype analyses require CONWAY_REFERENCE=full')
    info=read(TAB/f'conway_{phase}_qc.tsv')
    roster=read(ROSTER).set_index('gsm').loc[info.gsm].reset_index()
    assert len(roster)==len(info) and roster.gsm.equals(info.gsm)
    assert roster.input_gsm.equals(info.input) and roster.run_accession.equals(info.run)
    z=pd.concat([roster[['gsm','cell','mark','origin','rep','input_gsm','run_accession','title','test_side','phase']],
                 info[['autosomes','mouse_only','fly_only','unique_endpoints','n_A','n_B','rx','control_ratio','spike_support']]],axis=1)
    assert not z.duplicated(['cell','mark','rep']).any()
    assert np.all(z.n_A+z.n_B==z.autosomes)
    return z

def counts_5k(meta,mode):
    data=[]
    for q in meta.itertuples(index=False):
        f=BASE/(q.gsm+'.npz')
        check=json.loads((BASE/(q.gsm+'.json')).read_text())
        assert hash_file(f)==check['sha']
        with np.load(f) as src:
            y=src[mode]
            assert y.min()>=0 and len(y)==check['n_bins']
            data.append(y)
    return np.column_stack(data)

def expand(d,y,width):
    m=width//5
    vals=[]
    for c in AUTO:
        use=d.chrom.eq(c).to_numpy()
        block=y[use]
        n=len(block)//m
        z=block[:m*n].reshape(n,m,y.shape[1]).sum(axis=1,dtype=np.int64)
        assert z.min()>=0
        np.testing.assert_array_equal(z[n//2],block[m*(n//2):m*(n//2+1)].sum(axis=0))
        vals.append(z)
    return np.vstack(vals).astype(float)

class Panel:
    def __init__(self,phase,width,mode='all',drop_mask=True):
        assert width in [5,25,50,100] and mode in METHODS
        p=controls(phase).copy()
        depth_key=dict(all='autosomes',distinct='unique_endpoints',half_A='n_A',half_B='n_B')[mode]
        raw=pd.read_parquet(BINS,use_threads=False)
        assert raw.chrom.drop_duplicates().tolist()==AUTO
        cov=aggregate(raw,width)
        cov['held']=cov.chrom.isin(HOLDOUT)
        cov['center']=cov.start+width*500
        use=~cov.masked if drop_mask else np.ones(len(cov),dtype=bool)
        self.d=cov[use].reset_index(drop=True)
        self.d['row']=np.arange(len(self.d))
        self.d['gc_prop']=self.d.gc/(width*1000)
        self.d['cg_log']=np.log1p(self.d.cg)
        self.raw=expand(raw,counts_5k(p,mode),width)[use]
        assert len(self.raw)==len(self.d)
        p['depth']=p[depth_key]
        assert p.depth.min()>0 and p.autosomes.min()>0
        p['cpm_factor']=1.e6/p.depth
        # Calibration estimates: mouse IP / fly IP, divided by mouse input / fly input.
        # A duplicate or half library alternative keeps the full library calibration
        # factor and reweights the within-mouse distribution only.
        p['rx_factor']=1.e6/p.fly_only.where(p.fly_only>0)/p.control_ratio*p.autosomes/p.depth
        p['dm_factor']=1.e6/p.fly_only.where(p.fly_only>0)*p.autosomes/p.depth
        # Fraction of all autosomal counts, times chromosome copy visibility in an input.
        self.meta=p
        self.mode=mode
        self.width=width
        self.phase=phase
        self.cpm=self.raw*p.cpm_factor.to_numpy()
        self.log=np.log2((self.raw+.5)*p.cpm_factor.to_numpy())

    def available(self,cell,mark):
        return bool((self.meta.cell.eq(cell)&self.meta.mark.eq(mark)).any())

    def names(self,cell,mark):
        p=self.meta
        return p[p.cell.eq(cell)&p.mark.eq(mark)].sort_values('rep')

    def counts(self,cell,mark,scale='raw',pseudo=0):
        q=self.names(cell,mark)
        if q.empty:raise ValueError((cell,mark,'no library'))
        y=self.raw[:,q.index]+pseudo
        if scale!='raw':
            factor=q[scale+'_factor'].to_numpy()
            if not np.isfinite(factor).all() or factor.min()<=0:raise ValueError((cell,mark,scale,'unsupported scale'))
            y=y*factor[None,:]
        return y

    def change(self,comparison,mark,scale='cpm',pseudo=.5):
        first,second=CONTRASTS[comparison]
        a=self.counts(first,mark,scale,pseudo);b=self.counts(second,mark,scale,pseudo)
        assert a.shape==b.shape and a.min()>0 and b.min()>0
        return np.log2(b/a)

    def terms(self,cell,mark):
        a=self.counts(cell,mark,'cpm')
        b=np.log2(self.counts(cell,mark,'cpm',.5))
        return a,b

def delete_bounds(v,d):
    n=len(d)
    z=student.ppf(.975,n-1)*np.sqrt(((d-d.mean())**2).sum()*(n-1)/n)
    return v-z,v+z

def calibration(phase):
    p=Panel(phase,50)
    d=p.d
    support={ 'genome':np.ones(len(d),bool),'WT_active':d.active.to_numpy(),'nongene_no_WTme3':d.quiet.to_numpy(),
             'WT_me3':d.wt_me3.to_numpy(),'WT_ub':d.wt_ub.to_numpy() }
    rows=[];checks=[];totals=[]
    for comparison,(first,second) in CONTRASTS.items():
        for mark in ['ub','tri','di','ac','input','ac_input']:
            if not (p.available(first,mark) and p.available(second,mark)):continue
            m=p.names(first,mark)
            b=p.names(second,mark)
            assert m.rep.tolist()==b.rep.tolist()
            control=p.counts(first,mark);mutant=p.counts(second,mark)
            for j in range(len(m)):
                key=dict(contrast=comparison,mark=mark,rep=j+1,first=m.gsm.iloc[j],second=b.gsm.iloc[j])
                for label,mask in support.items():
                    x=control[mask,j];y=mutant[mask,j]
                    checks.append(dict(**key,pop=label,n=len(x),rho=spearmanr(x,y).statistic,
                           zero_first=(x==0).sum(),zero_second=(y==0).sum(),mean_first=x.mean(),mean_second=y.mean(),
                           median_first=np.median(x),median_second=np.median(y)))
                    for scale in ['cpm','dm','rx']:
                        v=m.iloc[j][scale+'_factor'];w=b.iloc[j][scale+'_factor']
                        if not np.isfinite(v+w):raise ValueError((key,scale,'unavailable'))
                        a=np.log2((y+.5)*w/((x+.5)*v))
                        fold=np.log2(y.mean()*w/(x.mean()*v))
                        rows.append(dict(**key,pop=label,scale=scale,n=len(a),first_mean=x.mean()*v,second_mean=y.mean()*w,
                            ratio=fold,median=np.median(a),mean_log=a.mean(),q10=np.quantile(a,.1),q90=np.quantile(a,.9),
                            positive=(a>0).sum(),negative=(a<0).sum(),above_one=(a>1).sum(),below_neg_one=(a< -1).sum()))
                r=m.iloc[j];q=b.iloc[j]
                totals.append(dict(**key,first_rx=r.rx,second_rx=q.rx,log2_rx=np.log2(q.rx/r.rx),
                              fly_change=np.log2((q.mouse_only/q.fly_only)/(r.mouse_only/r.fly_only)),
                              input_change=np.log2(q.control_ratio/r.control_ratio),fly_min=min(q.spike_support,r.spike_support)))
    test=pd.DataFrame(totals)
    np.testing.assert_allclose(test.log2_rx,test.fly_change-test.input_change,atol=1e-8)
    agreements=[]
    for c in p.meta.cell.unique():
        for mark in ['ub','tri','di']:
            if len(p.names(c,mark))!=2:continue
            a=p.counts(c,mark)
            for pop,mask in support.items():
                z=a[mask]
                agreements.append(dict(type='level',subject=c,mark=mark,pop=pop,n=len(z),rho=spearmanr(*z.T).statistic))
    for comparison,(first,second) in CONTRASTS.items():
        for mark in ['ub','tri','di']:
            if len(p.names(first,mark))!=2 or len(p.names(second,mark))!=2:continue
            a=p.change(comparison,mark)
            for pop,mask in support.items():
                z=a[mask]
                agreements.append(dict(type='response',subject=comparison,mark=mark,pop=pop,n=len(z),rho=spearmanr(*z.T).statistic))
    write(pd.DataFrame(rows),TAB/f'conway_{phase}_levels.tsv')
    write(pd.DataFrame(checks),TAB/f'conway_{phase}_density.tsv')
    write(test,TAB/f'conway_{phase}_spike.tsv')
    write(pd.DataFrame(agreements),TAB/f'conway_{phase}_agreement.tsv')
    write(p.meta,TAB/f'conway_{phase}_scales.tsv')
    print(test.round(3).to_string(index=False))
    t=pd.DataFrame(agreements)
    print(t[t.type.eq('response')].round(3).to_string(index=False))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('phase',choices=['first','rescue','all'])
    calibration(a.parse_args().phase)
