# reviews/dyads/check_neighbors.py
"""A separate Tabix and itertools implementation of the within-flank comparison."""
from common import *
import pysam,contextlib,itertools
from scipy.stats import t

HERE=Path(__file__).resolve().parent
meta=read(R/'manifests/evoc_samples.tsv').query("stage=='adult'").reset_index(drop=True)
ADULT_DIR=Path(os.environ.get('ADULT_QUANT',P/'quant_CG_adult'))
LOOKUP=W/'retained/dyads/neighbors'
rng=np.random.default_rng(410937)
FRANK=W/'retained/development/frank'
cases={'atac_loss':pd.read_parquet(W/'retained/spatial/atac.parquet',use_threads=False).query("selected and direction=='loss'"),
       'frank_Late':pd.read_parquet(FRANK/'anchors.parquet',use_threads=False).query("ac_class=='Late' and distal and clean")}


def read_sites(readers,tracks,c,u):
    # Early tracks only set coverage. The legacy adult tracks must also be present.
    support=None
    for reader in tracks:
        z=reader.intervals(c,u-2000,u+2001)
        coords={start for start,end,x in (z or []) if 500<abs(start-u)<=2000}
        support=coords if support is None else support & coords
    rows={}
    for j,r in enumerate(readers):
        for line in r.fetch(c[3:],u-2001,u+2003):
            v=line.split('\t')
            pos=int(v[1])-1
            if pos not in support:continue
            s,m,h,n=map(int,v[2:6])
            if s+n==0:continue
            if pos not in rows:rows[pos]={}
            rows[pos][j]=[100*s/(s+n),100*m/(s+n),100*h/(s+n)]
    return {k:np.array([z[j] for j in range(8)]) for k,z in rows.items() if len(z)==8}


def calculate(sites,seq,c,test):
    train=[int(j) for j in meta.index[(meta.batch!=test)&meta.condition.eq('control')]]
    ctrl=[int(j) for j in meta.index[(meta.batch==test)&meta.condition.eq('control')]]
    mut=[int(j) for j in meta.index[(meta.batch==test)&meta.condition.eq('mutant')]]
    eligible={}
    for x,v in sites.items():
        frag=seq.fetch(c,x-50,x+52).upper()
        assert frag[50:52]=='CG'
        if set(frag)-set('ACGT'):continue
        s,m,h=v[train].mean(0)
        if s<10 or s>=90 or m+h==0:continue
        eligible[x]=(s,100*h/(m+h),v[mut].mean(0)-v[ctrl].mean(0))
    out=[]
    for k,l in itertools.combinations(eligible,2):
        if abs(k-l)>200:continue
        a,b=eligible[k],eligible[l]
        if abs(a[0]-b[0])>5.00000001 or abs(a[1]-b[1])<19.99999999:continue
        out.append(np.sign(a[1]-b[1])*(a[2]-b[2]))
    if len(out)==0:raise ValueError((c,len(sites),test))
    return len(out),np.mean(out,axis=0)


def check():
    import pyBigWig
    reviewed=[]
    with contextlib.ExitStack() as stack:
        a=read(R/'manifests/evoc_samples.tsv')
        readers=[stack.enter_context(pysam.TabixFile(str(ADULT_DIR/(sid+'.genome.modc_quant.tsv.gz')))) for sid in meta.sample_id]
        tracks=[stack.enter_context(pyBigWig.open(str(P/name))) for name in a.mc]
        ref=stack.enter_context(pysam.FastaFile(str(FA)))
        for c in AUTO:
            output=pd.read_parquet(LOOKUP/(c+'.parquet'),use_threads=False)
            for label,panel in cases.items():
                pool=output[(output.panel==label)&output.window.eq('flank')&output.pair.isin(['batch1','batch2'])]
                assert panel[panel.chrom.eq(c)].center.is_unique
                q=pool.iloc[rng.choice(len(pool),6,replace=False)]
                for row in q.itertuples():
                    assert ((panel.chrom==c)&(panel.center==row.center)).sum()==1
                    sites=read_sites(readers,tracks,c,row.center)
                    n,delta=calculate(sites,ref,c,int(row.pair[-1]))
                    assert row.n_pairs==n
                    original=[row.adult_S,row.adult_M,row.adult_H]
                    np.testing.assert_allclose(original,delta,rtol=1.e-8,atol=1.e-8)
                    reviewed.append(dict(panel=label,chrom=c,center=row.center,test=row.pair,n_same=n,
                                    max_error=max(abs(original-delta)),dS=delta[0],dM=delta[1],dH=delta[2]))
            print(c,len(reviewed),flush=True)
    z=pd.DataFrame(reviewed)
    print(z.groupby('panel').agg({'max_error':'max','n_same':['sum','max']}))
    write(z,HERE/'neighbors.tsv',float_format='%.12g')


if __name__=='__main__':check()
