# investigations/em_strands/exchange.py
"""Joint adult genotype exchanges with both the EM-seq measurement and evoC screen.

Use the unselected uniform sample alone to accommodate new directions
that would not have been sampled under the original panel augmentation.
"""
from primary import *
import pyarrow.parquet as pq
from itertools import product
from collections import defaultdict


def acquire():
    d,v,n,pct=decode()
    selected=d.background.to_numpy()
    q=d[selected].reset_index(drop=True)
    z=read(R/'investigations/acquisition/results/tiles.tsv').set_index('chrom')
    source=W/'retained/acquisition/tiles'
    rows=[]
    for chrom,x in q.groupby('chrom',sort=False):
        f=source/f'{chrom}.parquet'
        assert hash_file(f)==z.at[chrom,'sha256']
        t=pd.read_parquet(f,columns=['start','wide','clean','n',*[f'total{i}' for i in range(16)]],use_threads=False)
        m=t.set_index('start').loc[x.start]
        assert m.clean.all() and m.n.min()>=5
        rows.append(m.set_axis(x.index))
    values=pd.concat(rows).sort_index()
    assert values.index.equals(q.index)
    keep=values.wide.to_numpy()
    t=values[[f'total{i}' for i in range(16)]].to_numpy(float)
    assert np.isfinite(t).all() and t.min()>=0. and t.max()<=100.
    for screen in SPLITS:
        y,a=map(int,screen)
        delta=t[:,[7+a,9+a]].mean(1)-t[:,[y-1,y+1]].mean(1)
        for group,cond in [('gain',delta>=20),('stable',abs(delta)<=5),('loss',delta<=-20)]:
            np.testing.assert_array_equal(q[group+screen],cond&keep)
    print(len(q),'original group definitions checked for four screens, wide',keep.sum())
    return q,t,keep,matrix(q),v[selected],n[selected]


def main():
    d,tot,wide,X,v,n=acquire()
    # Rows are in EM pair order: M1 M2 F1 F2. Index control then mutant.
    idx=np.array([[10,11,8,9],[14,15,12,13]])
    assert PAIRS==['M1','M2','F1','F2']
    em=v[:,:,0]-v[:,:,1]
    ctr=np.arange(4)
    shifts=em[:,ctr+4]-em[:,ctr]
    rows=[]
    for assignment in product([0,1],repeat=4):
        x=np.asarray(assignment,dtype=int)
        name=''.join(map(str,x))
        ctrl=idx[x,ctr]
        b=shifts*(1-2*x)
        for batch in [1,2]:
            eval_ids=np.array([batch-1,batch+1])
            discovery=np.array([2-batch,4-batch])
            assert not set(eval_ids)&set(discovery)
            adult=tot[:,ctrl[discovery]].mean(1)
            diff=b[:,eval_ids].mean(1)
            for early in [1,2]:
                change=adult-tot[:,[early-1,early+1]].mean(1)
                for depth in [1,3]:
                    ok=wide&(n.min((1,2))>=depth)
                    for group,eligible in [('gain',change>=20),('loss',change<=-20),('stable',abs(change)<=5)]:
                        sel=eligible&ok
                        response=np.column_stack([diff[sel],b[sel][:,eval_ids]])
                        coef,residuals,rank,sv=np.linalg.lstsq(X[sel],response,rcond=None)
                        assert rank==len(TERMS) and sv.max()/sv.min()<100
                        np.testing.assert_allclose(coef[:,0],coef[:,1:].mean(1),atol=1.e-8)
                        rows.append(dict(assignment=name,early=early,measured_batch=batch,
                                    depth=depth,group=group,n=sel.sum(),male=coef[1,1],female=coef[1,2],
                                    **dict(zip(TERMS,coef[:,0]))))
    table=pd.DataFrame(rows)
    key=['assignment','depth','group']
    summary=table.groupby(key,as_index=False).agg(**{k:(k,'mean') for k in TERMS+['male','female']},
                                             n_min=('n','min'),n_max=('n','max'))
    g=summary[summary.group=='gain'].set_index(key[:2])
    s=summary[summary.group=='stable'].set_index(key[:2])
    delta=(g.drop(columns=['group','n_max','n_min'])-s.drop(columns=['group','n_max','n_min'])).reset_index()
    delta['group']='gain_minus_stable'
    combined=pd.concat([summary,delta],ignore_index=True)
    tail=[]
    for (depth,group),q in combined.groupby(['depth','group']):
        assert len(q)==16
        for term in ['A','B','TM','D1','shift_A','shift_TM']:
            y=q[term]
            obs=q.loc[q.assignment=='0000',term].item()
            tail.append(dict(depth=depth,group=group,term=term,observed=obs,at_or_below=int((y<=obs).sum()),
                  abs_at_least=int((y.abs()>=abs(obs)).sum()),min=y.min(),max=y.max(),n=len(y)))
    test=pd.DataFrame(tail)
    write(table,TAB/'exchange_screens.tsv.gz')
    write(combined,TAB/'exchanges.tsv')
    write(test,TAB/'exchange_counts.tsv')
    print(test.query("term=='A'").to_string(index=False))
    print(combined.query("group=='gain' and depth==3").round(4).to_string(index=False))


if __name__=='__main__':main()
