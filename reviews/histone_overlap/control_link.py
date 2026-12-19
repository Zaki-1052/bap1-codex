# reviews/histone_overlap/control_link.py
"""Connect the controls in the fragment test to the source DiffBind results by quantitative signatures."""
from controls import *

def raw_bam(path):
    x=[]
    with pysam.AlignmentFile(path,'rb',threads=1) as f:
        for c in segs:
            for a in f.fetch('chr'+str(c),left-5000,right+5000):
                if a.is_read1 and a.is_proper_pair and not a.is_secondary and not a.is_supplementary and a.mapping_quality>=30:
                    start=min(a.reference_start,a.next_reference_start)
                    x.append((c,start,start+abs(a.template_length)))
    return pd.DataFrame(x,columns=['ch','start','end'])
def raw_archive(path):
    q=pq.read_table(source(path),use_threads=False,filters=[('ch','in',segs),('left','>=',left-5000),('left','<',right+5000),('mapq','>=',30)]).to_pandas(use_threads=False)
    return pd.DataFrame({'ch':q.ch,'start':q.left,'end':q.left+q.span})

def profile(features,v):
    g=v.assign(chrom='chr'+v.ch.astype(str))
    return counts(features,g)
def col_center(values):
    a=np.log2(1+values)
    return a-a.mean(axis=1,keepdims=True)
def main(folder):
    print(sys.version,pd.__version__,np.__version__,pysam.__version__)
    samples=pd.read_table(source(folder/'libraries.tsv'))
    rows=[]
    for group in ['Dev_early','Dev_late','GenoEarly','GenoLate']:
        key=group.split('_')[0]
        d=input_table(key)
        d=d[d.chrom.isin(['chr'+str(c) for c in segs])&(d.start>=left+1)&(d.end<=right)].copy()
        label=samples[samples.group.eq(group)]
        if key!='GenoLate':
            path=only(inputs[key].parent,'*normalized_counts.csv')
            f=pd.read_csv(source(path),index_col=0).rename(columns={'seqnames':'chrom'})
            ref=d.merge(f[POS+label.sample_sheet.tolist()],on=POS,validate='1:1',how='left')
            assert ref[label.sample_sheet.tolist()].notna().all().all()
            v=ref[label.sample_sheet.tolist()].to_numpy()
        d.start-=1
        vals=np.stack([profile(d,(raw_archive if key=='GenoLate' else raw_bam)(Path(file))) for file in label.source],axis=1)
        if key!='GenoLate':
            m=np.corrcoef(col_center(vals).T,col_center(v).T)[:len(label),len(label):]
            print(group,len(d),'tested rows',m.round(3))
            for i,s in enumerate(label.sample_sheet):
                for j,t in enumerate(label.sample_sheet):
                    rows.append(dict(group=group,raw=s,DPA=t,n=len(d),correlation=m[i,j]))
        else:
            # Direct group signature validation. Do not infer exact replicate identity from a group mean.
            meta=pd.read_table(source(INV/'fragments/results/public_metadata.tsv'))
            muts=meta.loc[meta.public_name.str.startswith('H2AK119ubLateMut',na=False),'run_accession'].tolist()
            assert len(muts)==6
            other=np.stack([profile(d,raw_archive(WORK/'retained/fragments'/(i+'.parquet'))) for i in muts],axis=1)
            # A library-scale offset has little effect on ranks, but avoid giving deeper libraries higher weight.
            y=np.hstack([vals,other])
            z=np.log2(1+y/y.mean(axis=0)*100)
            ctrl=z[:,:6].mean(axis=1)
            mut=z[:,6:].mean(axis=1)
            for name,a,b in [('control',ctrl,d.Conc_ctrl),('mutant',mut,d.Conc_mut),('mutant_minus_control',mut-ctrl,d.Fold)]:
                rho=spearmanr(a,b).statistic
                print(name,len(d),'rank correlation',rho)
                rows.append(dict(group=group,raw=name,DPA=name,n=len(d),correlation=rho))
    pd.DataFrame(rows).to_csv(folder/'count_correspondence.tsv',sep='\t',index=False)
    manifest(folder/'count_sources.tsv')
    print('PASS')
if __name__=='__main__':main(Path(sys.argv[1]))
