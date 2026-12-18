# investigations/architecture/code/reselect.py
"""Transfer reference selection across healthy donors, without reusing their scores."""
from matching import *

def run():
    d,a,e,M,b=features()
    mask=read('site_counts.tsv').set_index('idx').loc[d.index].n_common.ge(100).to_numpy()
    d=d[mask]
    groups={k:[r[mask] for r in by_group(M[k])] for k in ('hmc','mc','fraction','total','ub','ac','me3')}
    groups.update({k:np.split(b[k][mask],4,axis=1) for k in ['pc','transAB','raw_color','u10_near','u10_trans']})
    orig=read('matched.tsv.gz').query("form=='mid'")
    reused=np.r_[orig.gain_idx,orig.loss_idx]
    rows=[];selected=[]
    for source,early,late in [('B6','B14','B56'),('F1','F14','F56'),('L','B14L','B56L'),('H','B14H','B56H')]:
        # match() and its base adjustment use these two analysis slots.
        # The renaming is local to selection. Other reference values are
        # available for diagnostics but do not enter any pairing criterion.
        r=d.copy()
        r['raw_B14']=d['raw_'+early]
        r['raw_B56']=d['raw_'+late]
        p,_=match(r,'mid')
        g=d.index.to_numpy()[p.gain]
        h=d.index.to_numpy()[p.loss]
        if source=='B6':
            assert np.array_equal(g,orig.gain_idx) and np.array_equal(h,orig.loss_idx)
        fresh=~(np.isin(g,reused)|np.isin(h,reused))
        selected.append(pd.DataFrame({'reference':source,'gain_idx':g,'loss_idx':h,'fresh':fresh}))
        for label,subset in [('full',p),('disjoint',p[fresh])]:
            if not len(subset):continue
            for mark,values in groups.items():
                v=[m[subset.gain]-m[subset.loss] for m in values]
                contrast=np.column_stack([m.mean(axis=1) for m in v])
                for test,c in CON.items():
                    stat=welch([x.mean(axis=0) for x in v],c)
                    rows.append(dict(reference=source,subset=label,pairs=len(subset),assay=mark,test=test,
                                     pos=((contrast@c)>0).sum(),**stat))
    df=pd.DataFrame(rows)
    write(df,'reselected.tsv')
    write(pd.concat(selected),'reselected_pairs.tsv')
    print(df.query("test=='interaction' & assay in ['pc','hmc','mc','u10_near']").round(4).to_string(index=False))
if __name__=='__main__':run()
