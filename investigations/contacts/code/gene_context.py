# investigations/contacts/code/gene_context.py
"""Per-library check of the H3K36me2 context result at protein-coding genes."""
from common import *
from multi25 import CORE,metadata,library_model
from scipy.stats import spearmanr
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)

REF=ROOT.parent/'noncg/results'
MASTER=CORE/'regions/genes_body.parquet'
KEY=['chrom','start','end','gene_id']

def measurements():
    inputs=[MASTER,REF/'deep_counts.tsv.gz',REF/'deep_meta.tsv',REF/'pilot_genes.tsv.gz']
    data=pd.read_parquet(MASTER,use_threads=False)
    gene=pd.read_csv(inputs[3],sep='\t').rename(columns={'chr':'chrom'})
    n0=len(gene)
    gene=gene.loc[gene.analysis].copy()
    gene=gene.merge(data,on=KEY,suffixes=('','_extra'),validate='one_to_one')
    print('pilot genes',n0,'analysis and primary matched',len(gene))
    assert len(gene)==19600
    tr,ev,md=metadata()
    colnames={}
    for mark in ['ub','k36me2','k36me3','gst']:
        sample=md[(md.mark==mark)&(md.stage=='adult')].sort_values(['condition','replicate'])
        scores=gene[sample.track].rank(pct=True)*100.
        a,b=np.split(scores.to_numpy(),2,axis=1)
        gene[mark+'_ctrl']=a.mean(axis=1)
        gene[mark+'_level']=.5*(a+b).mean(axis=1)
        gene[mark+'_shift']=(b-a).mean(axis=1)
        if mark=='gst': colnames['gst']=(sample,scores.to_numpy())
    for age in ['adult','P12']:
        sub=ev[ev.stage==age]
        for k in ['mc','hmc','total']:
            m=gene[[a+'_mc' for a in sub.sample_id]].to_numpy(dtype=float)*100.
            h=gene[[a+'_hmc' for a in sub.sample_id]].to_numpy(dtype=float)*100.
            x={'mc':m,'hmc':h,'total':m+h}[k]
            colnames[age+'_'+k]=(sub.rename(columns={'sample_id':'track'}),x)
    cnt=pd.read_csv(inputs[1],sep='\t')
    labels=pd.read_csv(inputs[2],sep='\t').rename(columns={'genotype':'condition','sample_id':'track'})
    labels['batch']='unknown'
    def matrix(k):
        return cnt.pivot(index='gene_id',columns='sample_id',values=k).loc[gene.gene_id,labels.track].to_numpy()
    for mark in ['CA','CY']:
        x=100*matrix(mark+'_meth_reads')/matrix(mark+'_total_coverage')
        truth=gene[mark+'_d_raw'].to_numpy()
        m=labels.condition.eq('mut').to_numpy()
        np.testing.assert_allclose(x[:,m].mean(axis=1)-x[:,~m].mean(axis=1),truth,atol=1.e-7)
        colnames['deep_'+mark]=(labels,x)
    colnames['deep_CA_minus_CY']=(labels,colnames['deep_CA'][1]-colnames['deep_CY'][1])
    file_index(inputs,'gene_context_files.tsv')
    return gene,colnames

def assess():
    d,scores=measurements()
    print('clean and long',int(((d.width>=50000)&~d.black&(d.n_same==0)).sum()))
    rows=[];totals=[];observed=[]
    for mode,include in [('long',d.width.ge(50000)&~d.black&d.n_same.eq(0)),('clean',~d.black&d.n_same.eq(0)),('all',d.analysis)]:
        keep=include&d.ncg.ge(10)
        gene=d.loc[keep].copy()
        for grouping in ['k36me2_level','k36me2_ctrl','k36me3_level']:
            for nquant in [3,5]:
                k=pd.qcut(gene[grouping],nquant,labels=False)+1
                u=pd.qcut(gene.ub_shift,nquant,labels=False)+1
                mask=[(k==a)&(u==b) for a,b in [(nquant,nquant),(nquant,1),(1,nquant),(1,1)]]
                counts=[int(m.sum()) for m in mask]
                if grouping=='k36me2_level' and mode=='long':
                    tab=gene[KEY+['name','ub_shift','k36me2_level','k36me2_shift','k36me2_ctrl',
                                  'CA_d_raw','CY_d_raw','emseq_CAC_delta','wgbs_CAC_delta']].assign(k=k,u=u)
                    tsv(tab,f'gene_context_{nquant}.tsv.gz')
                for outcome,(lab,x) in scores.items():
                    x=x[keep]
                    assert len(x)==len(k) and np.isfinite(x).all()
                    val=[x[m].mean(axis=0) for m in mask]
                    high=val[0]-val[1];low=val[2]-val[3]
                    tests=library_model(lab,high-low)
                    ctrl=lab.condition.eq('ctrl').to_numpy()
                    assert ctrl.sum()*2==len(lab)
                    def effect(v):
                        return v[~ctrl].mean()-v[ctrl].mean()
                    np.testing.assert_allclose(effect(high-low),tests[0],atol=1.e-7)
                    rows.append([mode,grouping,nquant,outcome,len(gene),*counts,effect(high),effect(low),*tests])
                    for j,r in enumerate(lab.itertuples()):
                        totals.append([mode,grouping,nquant,outcome,r.track,r.condition,r.sex,high[j],low[j],high[j]-low[j]])
                for other in ['CA_d_raw','CA_d_ols_lambda','CA_d_quantile','emseq_CAC_delta','wgbs_CAC_delta','emseq_CC_delta','wgbs_CC_delta']:
                    means=[gene.loc[m,other].mean() for m in mask]
                    observed.append([mode,grouping,nquant,other,*means,means[0]-means[1]-means[2]+means[3]])
    a=pd.DataFrame(rows,columns=['cohort','grouping','n_quantiles','outcome','genes','n_HH','n_HL','n_LH','n_LL',
                    'U_shift_high_K','U_shift_low_K','interaction','se','lo','hi','p','df'])
    b=pd.DataFrame(totals,columns=['cohort','grouping','n_quantiles','outcome','sample','group','sex','high','low','interaction'])
    c=pd.DataFrame(observed,columns=['cohort','grouping','n_quantiles','outcome','HH','HL','LH','LL','interaction'])
    print(a.query('cohort=="long" and grouping=="k36me2_level"').round(3).to_string(index=False))
    tsv(a,'gene_context_contrasts.tsv');tsv(b,'gene_context_samples.tsv');tsv(c,'gene_context_others.tsv')

if __name__=='__main__':
    info();assess()
