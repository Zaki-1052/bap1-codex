# investigations/asymmetry/histone_sensitivity.py
"""Repeat the fixed-grid results without K36me3 or using the full K36me2 experiment."""
from scale import *
from track_catalog import tracks
from common import W,read,write,R,Path

def full_k36(d,w):
    # Use sample labels as in the preparation workbook. Male pairs 1–3 and female pairs 4–6.
    # Means across the original 1 kb signal tiles recover exact arm means.
    tbl=tracks().query("stage=='adult' and mark=='k36me2'").sort_values(['condition','replicate'])
    assert len(tbl)==12 and set(tbl.replicate)==set(range(1,7))
    out=d.copy()
    for c,rows in d.groupby('chrom').indices.items():
        raw=pd.read_parquet(W/'retained/regions/tiles'/(c+'.parquet'),columns=tbl.track.tolist(),use_threads=False).to_numpy(float)
        n=len(raw)//(2*w)
        values=raw[:n*2*w].reshape(n,2,w,12).mean(axis=2)
        j=d.start.to_numpy()[rows]//(2000*w)
        assert np.array_equal(j*2000*w,d.start.to_numpy()[rows])
        for name,ids in [('A',[1,2,3]),('B',[4,5,6])]:
            a=tbl.replicate.isin(ids)
            left=values[j][:,:,a&tbl.condition.eq('ctrl')].mean(axis=2)
            right=values[j][:,:,a&tbl.condition.eq('mut')].mean(axis=2)
            ctrl=np.log2(left+.25)
            mut=np.log2(right+.25)
            key='k36me2_'+name
            out.loc[out.index[rows],key]=np.diff(mut-ctrl,axis=1).ravel().astype('f4')
            out.loc[out.index[rows],key+'ctrl']=np.diff(ctrl,axis=1).ravel().astype('f4')
            out.loc[out.index[rows],key+'ctrlmean']=ctrl.mean(axis=1).astype('f4')
    return out

def run_variants():
    outcomes=[]
    cols=set(['chrom','start','end','share_ok','pc_complete','arm_kb'])
    for k in FAMILIES+EXTRA+TARGETS:
        cols.update([k+'_A',k+'_B'])
        if k not in ['mc','share']:
            for g in ['A','B']:cols.update([k+'_'+g+'ctrl',k+'_'+g+'ctrlmean'])
    for k in ['nref','ncg','gc']:cols.update([k+'_L',k+'_R'])
    for k in ['e_sum','e_hmc','e_me3','e_ub','e_ac']:cols.update([k+'_ctrl',k+'_ctrlmean'])
    original=read(TAB/'grid_prediction.tsv.gz')
    for w in [4,8,25,100,400]:
        d=frames(w,sorted(cols))
        layers=EXTRA if w>=25 else []
        inc=d.share_ok.eq(1)
        if layers:inc&=d.pc_complete.eq(1)
        d=d[inc].reset_index(drop=True)
        alt=full_k36(d,w)
        for case,sub,fam in [('primary',d,FAMILIES),('omit_K36me3',d,[m for m in FAMILIES if m!='k36me3']),
                  ('six_pairs',alt,FAMILIES),('both',alt,[m for m in FAMILIES if m!='k36me3'])]:
            for s,t in product(['A','B'],repeat=2):
                meta=dict(case=case,arm_kb=w,chip=s,dna=t,model='regional' if w>=25 else 'adjusted')
                labels,grams,m,g=matrices(sub,s,t,layers,True,fam)
                answer=leave_out(grams,len(labels))
                est,_=summarize(sub,labels,answer,meta)
                outcomes.extend(est)
        print('done',w,flush=True)
    q=pd.DataFrame(outcomes)
    keys=['arm_kb','model','mark','target','chip','dna']
    base=q.loc[q.case.eq('primary')].merge(original,on=keys,validate='one_to_one')
    assert len(base)==len(q[q.case.eq('primary')])
    for v in ['first','last','full','baseline']:np.testing.assert_allclose(base[v+'_x'],base[v+'_y'],rtol=1e-7,atol=1e-8)
    print('verified primary terms',len(base))
    write(q,TAB/'histone_sensitivity.tsv.gz')
    print(q.query("target=='sum' and mark in ['ub','k36me2','z','ac']").pivot_table(index=['arm_kb','mark'],columns='case',values='last').round(5).to_string())
if __name__=='__main__':run_variants()
