# investigations/tet_reference/code/crossed.py
"""Disentangle Purkinje and granule history at identical anchors."""
from spatial import *
def contrast(mask,gc_label,pc_label,history):
    # Factorial effects in equal cell means regardless of cell prevalence.
    a=gc_label.eq('late'); b=pc_label.eq('late')
    cell=[mask&z for z in [a&b,~a&b,a&~b,~a&~b]]
    ws={'pc_late':np.array([.5,.5,-.5,-.5]),'gc_late':np.array([.5,-.5,.5,-.5]),'interaction':np.array([1,-1,-1,1])}
    ws['pc_minus_gc']=ws['pc_late']-ws['gc_late']
    return cell,ws

if __name__=='__main__':
    e,c,f=paired('common')
    _,cl,fl=paired('libraries')
    cond=(c.n>0)&(f.n>0)
    rows=[]
    for source in ['gc','frank']:
        for hist in ['early','both','neither']:
            ok=cond&e.source.eq(source)&e.pc_hist.isin(['late',hist])
            cell,ws=contrast(ok,e.category,e.pc_hist,hist)
            sizes=[int(x.sum()) for x in cell]
            print(source,hist,sizes)
            for k,dat in [('core',stats(c)),('flank',stats(f)),('contrast',stats(c)-stats(f))]:
                data=dat.loc[:,[s+'_'+m for m in ['m','h','s'] for s in ['pcKO','baKO','pcDev','baDev']]]
                mean=np.array([data[z].mean().to_numpy() for z in cell])
                boot=np.array([intervals(data[z].assign(chrom=e.chrom)) for z in cell])
                libcols=[f'lib{j}_h' for j in range(8,16)]
                libs=cl[libcols] if k=='core' else fl[libcols] if k=='flank' else cl[libcols]-fl[libcols]
                libmeans=np.array([libs[z].mean().to_numpy() for z in cell])
                for term,w in ws.items():
                    scores=w@libmeans
                    bv=scores[4:]-scores[:4]
                    assert abs(bv.mean()-(w@mean)[data.columns.get_loc('baKO_h')])<1e-6
                    half=t.ppf(.975,3)*bv.std(ddof=1)/2
                    lo,hi=np.quantile(np.tensordot(w,boot,axes=1),[.025,.975],axis=0)
                    for j,name in enumerate(data.columns):
                        row=dict(anchor=source,pc_comparator=hist,window=k,contrast=term,mark=name,estimate=(w@mean)[j],lo=lo[j],hi=hi[j],**{z:v for z,v in zip(['n_late_late','n_early_late','n_late_comparator','n_early_comparator'],sizes)})
                        if name=='baKO_h':row.update(pool_lo=bv.mean()-half,pool_hi=bv.mean()+half,**{f'stratum_{p}':q for p,q in enumerate(bv)})
                        rows.append(row)
    out=pd.DataFrame(rows)
    write(out,O/'crossed.tsv')
    print(out.query("window=='contrast' and mark in ['baKO_h','pcKO_h'] and contrast!='interaction'").iloc[:,:9].round(3).to_string(index=False))
