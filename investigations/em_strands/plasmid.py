# investigations/em_strands/plasmid.py
"""Check for a genotype-linked strand preference in the pUC19 EM control.

Use the same four biochemical contrasts as on the genome. The circular
ends are joined only to define explanatory sequence contexts. They do
not alter the original alignment or the number of measured CG positions.
"""
from primary import *
from paired import pref
from itertools import product

REF=M/'biomodal/emseq/EM-seq/assets/methylation_controls.fa'
LEFT=237
RIGHT=309


def circular(seq,pos):
    doubled=seq*3
    center=pos+len(seq)
    return doubled[center-3:center+5]


def control():
    seq=REF.read_text().split('>plasmid_puc19c')[-1].replace('\n','').strip().upper()
    assert len(seq)==2686 and set(seq)==set('ACGT')
    d=read(CONTROL/'em_control_calls.tsv.gz')
    dyads=np.array(sorted(d.dyad.unique()))
    assert len(dyads)==173 and np.all(np.diff(dyads)>1)
    keys={k:i for i,k in enumerate(pref.load()[0])}
    x=pd.DataFrame(dict(coord=dyads,code=[keys[circular(seq,k)] for k in dyads]))
    x['shift']=[keys[w[:3]+'CG'+w[5:]] for w in (circular(seq,k+21) for k in dyads)]
    scores=matrix(x)
    print('control FASTA',hash_file(REF),'number of CpGs',len(x))
    print('lower and upper positions',dyads.min(),dyads.max())
    assay=[]
    for label in SAMPLES:
        table=d[d['sample']==label].set_index(['dyad','strand'])
        idx=pd.MultiIndex.from_product([dyads,['F','R']])
        turn=table.reindex(idx)
        assert len(turn)==len(table)==346
        n=turn.coverage.to_numpy().reshape(-1,2)
        m=turn.m.to_numpy().reshape(-1,2)
        assert np.isfinite(n).all() and (n>0).all() and (m<=n).all()
        p=100.*m/n
        np.testing.assert_allclose(p.ravel(),turn.freqC,atol=.00500001,rtol=0)
        assay.append((p,n))
    return dyads,scores,assay


def main():
    anchors,X,obs=control()
    rows=[];stats=[];points=[]
    for pad in [-1,0,10,20,50,100,200]:
        # Every dyad touching the segment is excluded together.
        use=~((anchors+1>=LEFT-pad)&(anchors<RIGHT+pad)) if pad>=0 else np.ones(len(X),bool)
        matrices=[]
        for sample,(p,n) in zip(SAMPLES,obs,strict=True):
            z=p[use]
            w=n[use]
            h=X[use]
            response=np.column_stack([z[:,0]-z[:,1],np.log2(w[:,0]/w[:,1]),z.mean(1)])
            mean=np.r_[response.mean(0),np.average(z,weights=w),w.sum(axis=0)]
            slopes=np.linalg.lstsq(h,response,rcond=None)[0]
            labels=['gap','mean_log_depth_ratio','level','pooled_level','forward_calls','reverse_calls']+[
                     k+'_'+j for k in TERMS for j in ['gap','log_depth_ratio','level']]
            result=np.r_[mean,slopes.ravel()]
            matrices.append(result)
            rows.append(dict(sample=sample,pad=pad,dyads=use.sum(),**dict(zip(labels,result))))
            if pad in [-1,10]:
                for pos,y,v,b in zip(anchors[use],z,w,h,strict=True):
                    points.append(dict(sample=sample,pad=pad,base0=pos,plus=y[0],minus=y[1],plus_n=v[0],minus_n=v[1],
                                       **dict(zip(TERMS,b))))
        a=np.stack(matrices)
        change=a[4:]-a[:4]
        lo,hi=t.interval(.95,3)
        b=change.mean(0)
        spread=change.std(axis=0,ddof=1)/2
        for i,k in enumerate(labels):
            stats.append(dict(pad=pad,dyads=use.sum(),field=k,control=a[:4,i].mean(),mutant=a[4:,i].mean(),
                effect=b[i],lo=b[i]+lo*spread[i],hi=b[i]+hi*spread[i],**dict(zip(PAIRS,change[:,i]))))
    summary=pd.DataFrame(stats)
    write(summary,TAB/'plasmid.tsv')
    write(pd.DataFrame(rows),TAB/'plasmid_pools.tsv')
    write(pd.DataFrame(points),TAB/'plasmid_data.tsv.gz')
    print(summary.query("field in ['A_gap','TM_gap','gap','pooled_level','A_log_depth_ratio']").round(4).to_string(index=False))


if __name__=='__main__':main()
