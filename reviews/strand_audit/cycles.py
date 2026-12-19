# reviews/strand_audit/cycles.py
"""Check read-cycle dependence and consistency of published Bismark outputs."""
import io,os
from collect import Path,check,tab,IDS,pd,np
B=Path(os.environ['REPOS'])/'mariner_hi-c/biomodal/qc-compare/wgbs/bismark'
qc=B/'summary/bismark_summary_report.txt'
check(qc)
q=tab(qc)
out=[]
for sample in IDS:
    r=q[q.File.str.contains(sample)].iloc[0]
    path=B/'methylation_calls'
    mb,=list((path/'mbias').glob(f'*{sample}*.txt'))
    met,=list((path/'splitting_report').glob(f'*{sample}*.txt'))
    check(mb);check(met)
    desc=met.read_text()
    print(desc.split('Processed')[0])
    assert all(k in desc for k in ('v0.25.1','Ignoring first 2 bp of Read 2','Ignoring last 2 bp of Read 2',
                                   'No overlapping methylation calls specified'))
    combined={'CpG':[],'CHG':[],'CHH':[]}
    for block in mb.read_text().strip().split('\n\n'):
        label=block.splitlines()[0]
        context,_,mate=label.split()
        df=pd.read_table(io.StringIO(block),skiprows=2)
        df.columns=['pos','m','u','pct','n']
        assert list(df.pos)==list(range(1,len(df)+1))
        assert np.all(df.m+df.u==df.n)
        combined[context].append(df)
        for which,mask in [('first',df.pos==1),('early',df.pos<=8),
                           ('interior',(df.pos>8)&(df.pos<=len(df)-8)),('late',df.pos>len(df)-8)]:
            f=df.loc[mask]
            out.append(dict(mouse=sample,mate=mate,context=context,range=which,
                            start=f.pos.min(),end=f.pos.max(),m=f.m.sum(),depth=f.n.sum(),pct=100*f.m.sum()/f.n.sum()))
    all_cg=pd.concat(combined['CpG'])
    assert all_cg.m.sum()==r['Methylated CpGs'] and all_cg.u.sum()==r['Unmethylated CpGs']
    main=pd.concat([a.iloc[8:-8] for a in combined['CpG']])
    print(sample,'CpG percent all, central',100*all_cg.m.sum()/all_cg.n.sum(),100*main.m.sum()/main.n.sum())
data=pd.DataFrame(out)
data.to_csv('results/cycles.tsv',sep='\t',index=False)
print(data.query('context=="CpG"').pivot(index=['mouse','mate'],columns='range',values='pct'))
