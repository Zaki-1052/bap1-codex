# investigations/contacts/code/partner_choice.py
"""Which of two equally distant loci has the more similar response?"""
from common import *
from mirror import BANDS,file25
from axes import cohort, forecast_cv, UK, PC, K3
from age_models import CURRENT, EARLY_DNA, EP
import argparse
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
LABELS=['fraction','total','mc','hmc']
SCHEMES=[('P13','ice','ctrl'),('adult','ice','ctrl'),('P13','raw','ctrl'),('P13','ice','mut'),('adult','ice','mut')]
BOUNDARIES=TADS/'results/early/consensus/consensus_control.tsv'

def methylation_data(d):
    columns=['chrom','start','nref','ncg','genes_bp','P13_ctrl','adult_ctrl',EP,PC,UK,K3]
    output=d[columns].copy()
    # For comparison against a balanced non-genotype contrast, retain sex
    # and negate the genotype contrast within males only.
    sel=[f'evoC-Bap1-{g}-{sex}{batch}_{mark}' for g in ['ctrl','mut'] for sex in ['F','M']
         for batch in ['','-B2'] for mark in ['total','fraction']]
    x=pd.read_parquet(CACHE/'multi25.parquet',columns=['chrom','start','clean','ncg',*sel],use_threads=False)
    x=x[x.clean&x.ncg.ge(10)].reset_index(drop=True)
    assert x.start.equals(d.start) and x.chrom.equals(d.chrom)
    for j,suf in enumerate(['','-B2'],start=1):
        for t in LABELS:
            output[f'{t}_b{j}']=d[f'adult_{t}_batch{j}']
            if t in ['total','fraction']:
                shifts=[]
                for sex in ['F','M']:
                    col=f'{sex}{suf}_{t}'
                    shifts.append(100*(x['evoC-Bap1-mut-'+col]-x['evoC-Bap1-ctrl-'+col]))
                np.testing.assert_allclose(.5*(shifts[0]+shifts[1]),output[f'{t}_b{j}'],atol=1e-9)
                output[f'null{t}_b{j}']=.5*(shifts[0]-shifts[1])
    terms=list(dict.fromkeys(CURRENT+EARLY_DNA+[EP,PC,UK,K3]))
    names=[f'{k}_b{j}' for k in ['fraction','total'] for j in [1,2]]
    y=output[names].to_numpy()
    adjusted=y-forecast_cv(d,{'adj':terms},y)['adj']
    for i,k in enumerate(names): output['resid'+k]=adjusted[:,i]
    return output

def append_rna(d):
    g=pd.read_parquet(CACHE/'annotated_genes.parquet',use_threads=False).query('primary').copy()
    g['start']=g.tss//25000*25000
    for i,ids in enumerate([[2,4,6],[3,5,9,10]],start=1):
        u=g[[f'adult_mut{j}' for j in ids]].mean(axis=1)
        v=g[[f'adult_ctrl{j}' for j in ids]].mean(axis=1)
        g[f'RNA_b{i}']=np.log2((u+1)/(v+1))
    agg=g.groupby(['chrom','start'])[['RNA_b1','RNA_b2']].mean().reset_index()
    return d.merge(agg,how='left',on=['chrom','start'],validate='one_to_one')

def gather(c,q,age,scheme,kind):
    with np.load(file25(age,scheme,c)) as h:
        data=h['observed_expected']
        assert h['samples'].tolist()==SAMPLES
    select=slice(0,3) if kind=='ctrl' else slice(3,None)
    vals=data[:,:,select]
    mean=vals.mean(axis=2)
    n=len(mean)
    ij=q.start.to_numpy()//25000
    valid=np.zeros(n,dtype=bool);valid[ij]=True
    i=ij[:,None]
    dist=np.arange(4,81)[None,:]
    left=np.maximum(0,i-dist)
    right=np.minimum(n-1,i+dist)
    a=mean[left,dist-1];b=mean[i,dist-1]
    use=(i-dist>=0)&(i+dist<n)&valid[left]&valid[right]&np.isfinite(a)&np.isfinite(b)&(a!=b)
    row,dcol=np.nonzero(use)
    center=ij[row]; distance=dcol+4
    lo=center-distance;hi=center+distance
    a=mean[lo,distance-1];b=mean[center,distance-1]
    plus=b>a; strong=np.maximum(a,b)/np.minimum(np.maximum(a,1e-7),np.maximum(b,1e-7))
    t=np.where(plus,hi,lo); s=np.where(plus,lo,hi)
    mat=np.full((n,len(q.columns)),np.nan)
    fields={}
    for col in q:
        if col!='chrom':
            f=np.full(n,np.nan); f[ij]=q[col].to_numpy(); fields[col]=f
    def same(x,k):
        f=fields[x]
        return np.abs(f[t]-f[s])<k
    ct=fields['P13_ctrl']
    ca=fields['adult_ctrl']
    def compartment(x):
        return (np.sign(x[t])==np.sign(x[s]))&(np.sign(x[t])==np.sign(x[center]))
    borders=pd.read_csv(BOUNDARIES,sep='\t')
    edges=np.sort(borders.loc[borders.chr.eq(c),'Coordinate'].to_numpy())
    assert len(edges)>10
    region=edges.searchsorted(np.arange(n)*25000+12500)
    no1=region[t]==region[center]; no2=region[s]==region[center]
    # Direction agreement in each of three libraries.
    consistent=np.all((vals[center,distance-1,:]>vals[lo,distance-1,:])==plus[:,None],axis=1)
    consistent&=np.all(vals[center,distance-1,:]!=vals[lo,distance-1,:],axis=1)
    score=strong>=2
    take={'all':np.ones(len(t),bool),'twofold':score,'below_twofold':~score,'fourfold':strong>=4,
          'twofold_each_agrees':score&consistent,'twofold_no_boundary':score&no1&no2,
          'twofold_cross_both':score&~no1&~no2,'twofold_pref_same_side':score&no1&~no2,
          'twofold_pref_crosses':score&~no1&no2,'twofold_same_early_compartment':score&compartment(ct),
          'twofold_same_both_compartments':score&compartment(ct)&compartment(ca),
          'twofold_similar_baseline':score&same('P13_ctrl',.15)&same('adult_ctrl',.15),
          'twofold_similar_shifts':score&same(EP,.1)&same(PC,.1)&same(UK,5),
          'twofold_noncoding':score&(fields['genes_bp'][t]==0)&(fields['genes_bp'][s]==0)&(fields['genes_bp'][center]==0),
          'twofold_high_coverage':score&(fields['ncg'][t]>=100)&(fields['ncg'][s]>=100)&(fields['ncg'][center]>=100)}
    for k,(l,h) in BANDS.items(): take['twofold_'+k]=score&(distance>=l)&(distance<=h)
    out=[]
    def measure(label,m,prefer,other,name,first,second):
        if name=='RNA':
            m=m&np.isfinite(first[center])&np.isfinite(first[prefer])&np.isfinite(first[other])
            m=m&np.isfinite(second[center])&np.isfinite(second[prefer])&np.isfinite(second[other])
        x=center[m];y=prefer[m];z=other[m]
        if not len(x): return
        err_a=np.abs(first[x]-second[y]); err_b=np.abs(first[x]-second[z])
        rev_a=np.abs(second[x]-first[y]); rev_b=np.abs(second[x]-first[z])
        win=.5+.25*(np.sign(err_b-err_a)+np.sign(rev_b-rev_a))
        dif=.5*(err_b+rev_b-err_a-rev_a)
        assert np.isfinite(dif).all()
        cnt=np.bincount(x,minlength=n)
        w=1/cnt[x]
        out.append([c,label,name,len(x),int((cnt>0).sum()),np.sum(win),w@win,w@(.5*(err_a+rev_a)),
                    w@(.5*(err_b+rev_b)),w@dif,w@distance[m],w@(np.sign(first[x])==np.sign(second[y])),
                    w@(np.sign(first[x])==np.sign(second[z]))])
    for name in LABELS+['residfraction','residtotal','nullfraction','nulltotal','RNA']:
        first=fields[name+'_b1']; second=fields[name+'_b2']
        for label,m in take.items():
            measure(label,m,t,s,name,first,second)
        # Same anchor and neighbors. Only the source of the contact direction changes.
        for offset,lab in [(10,'offset250kb'),(n//2,'opposite_half')]:
            a2=mean[(lo+offset)%n,distance-1]
            b2=mean[(center+offset)%n,distance-1]
            q0=(a2!=b2)&np.isfinite(a2)&np.isfinite(b2)&score
            measure(lab+'_actual',q0,t,s,name,first,second)
            measure(lab+'_control',q0,np.where(b2>a2,hi,lo),np.where(b2>a2,lo,hi),name,first,second)
        # Compare with translated contacts one or two 25 kb steps away along
        # the same diagonal. This score asks whether a local excess adds specificity.
        da=np.stack([mean[(lo+v)%n,distance-1] for v in [-2,-1,1,2]]).mean(axis=0)
        db=np.stack([mean[(center+v)%n,distance-1] for v in [-2,-1,1,2]]).mean(axis=0)
        ra=(a+.2)/(da+.2);rb=(b+.2)/(db+.2)
        m=np.isfinite(ra)&np.isfinite(rb)&((ra>rb*1.5)|(rb>ra*1.5))
        measure('focal_over_neighbors',m,np.where(rb>ra,hi,lo),np.where(rb>ra,lo,hi),name,first,second)
    return out

def main(spec):
    info()
    age,scheme,kind=SCHEMES[spec]
    d=append_rna(methylation_data(cohort()))
    tag='_'.join([age,scheme,kind])
    records=[]
    for c,q in d.groupby('chrom'):
        records.extend(gather(c,q,age,scheme,kind)); print(c,len(records))
    raw=pd.DataFrame(records,columns=['chrom','subset','outcome','triples','anchors','wins','weighted_wins','sum_preferred',
            'sum_other','sum_benefit','sum_distance','same_preferred','same_other'])
    tsv(raw,f'choice_chrom_{tag}.tsv.gz')
    stats=[]
    for (name,metric),block in raw.groupby(['subset','outcome']):
        rng=np.random.default_rng(921)
        N=len(block)
        boot=rng.multinomial(N,np.ones(N)/N,size=3000)
        sums=block.iloc[:,3:].sum()
        z=boot@block.anchors.to_numpy()
        p=np.quantile((boot@block.weighted_wins.to_numpy())/z,[.025,.975])
        s=np.quantile((boot@block.sum_benefit.to_numpy())/z,[.025,.975])
        stats.append([name,metric,N,sums.triples,sums.anchors,sums.sum_distance*25/sums.anchors,
            sums.wins/sums.triples,sums.weighted_wins/sums.anchors,*p,sums.sum_preferred/sums.anchors,
            sums.sum_other/sums.anchors,sums.sum_benefit/sums.anchors,*s,
            np.sum(block.sum_benefit>0),sums.same_preferred/sums.anchors,sums.same_other/sums.anchors])
    result=pd.DataFrame(stats,columns=['subset','outcome','chromosomes','triples','anchors','distance_kb',
          'win_fraction_unweighted','win_fraction','win_low','win_high','mae_preferred','mae_other',
          'mae_saved','mae_low','mae_high','chrom_better','same_preferred','same_other'])
    print(result.loc[result.subset.eq('twofold')].round(4).to_string(index=False))
    tsv(result,f'choice_{tag}.tsv')
    if spec==0:
        file_index([BOUNDARIES,TADS/'scripts/03_run_consensus.R',TADS/'results/early/consensus/consensus_summary.txt'],
                   'boundary_files.tsv')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('scheme',type=int,choices=range(len(SCHEMES)))
    main(ap.parse_args().scheme)
