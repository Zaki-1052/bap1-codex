# investigations/nanopore/score_export.py
"""Small, reviewable biochemical score table and a fixed-seed sample of linked strand counts."""
from data import np,pd,write,TAB,LABELS,profiles,COUNT_FIELDS,SAMPLES,get_map,AUTO
import tails


def main():
    w,rc,m,risk=profiles()
    z=m[-2]-m[-1]
    assert np.allclose(z[rc],-z)
    assert np.allclose(z[:,7:],0)
    table=pd.DataFrame(dict(index=np.arange(len(w)),plus_word=w,minus_word=w[rc],reverse_index=rc,
                            floor_flag=risk,palindrome=rc==np.arange(len(w))))
    for j,key in enumerate(LABELS):
        table['dyad_'+key]=m[0,:,j]
        if j<7:
            table['plus_'+key]=m[-2,:,j]
            table['minus_'+key]=m[-1,:,j]
            table['difference_'+key]=z[:,j]
    table['same']=(np.abs(z[:,0])>=1)&(np.sign(z[:,0])*z[:,2]>=.5)
    table['opposed']=(np.abs(z[:,0])>=1)&(np.sign(z[:,0])*z[:,2]<=-.5)
    assert table.same.sum()==782 and table.opposed.sum()==366
    write(table,TAB/'biochemical_scores.tsv.gz',float_format='%.12g')
    fields=LABELS[:7]
    ref=pd.DataFrame(dict(score=fields,rms_strand_difference=np.sqrt((z[:,:7]**2).mean(0)),
                          above_one=(np.abs(z[:,:7])>=1).sum(0)))
    write(ref,TAB/'oriented_scales.tsv',float_format='%.12g')
    # Only the lab screening labels, occupancy and sequence orientation enter this sample.
    # It is a reading aid and never enters an estimate.
    d=tails.get()
    rng=np.random.default_rng(85917)
    rows=[]
    for ci,c in enumerate(AUTO,1):
        if ci<5:continue
        p,q,step,visible,_=get_map(c)
        for name in ['gain','loss','gain_both','gain_ac_loss','loss_ac_loss']:
            for label in ['same','opposed']:
                idx=np.flatnonzero((d['chrom']==ci)&d['groups'][name,'11']&table[label].values[d['words']])
                chosen=rng.choice(idx,min(len(idx),6),replace=False)
                for j in chosen:
                    k=np.searchsorted(p,d['pos'][j])
                    assert p[k]==d['pos'][j] and visible[k]
                    word=d['words'][j]
                    for i,gsm in enumerate(SAMPLES):
                        for s in [0,1]:
                            col=d['raw'][j,i,s]
                            n=int(col[:3].sum())
                            assert n>=5
                            mm39_side=s^int(step[k]==-1)
                            rows.append(dict(selected_as=name,selection='11',comparison=label,chrom=c,
                                tile_start=d['start'][j],cg_start10=p[k],cg_start39=q[k],
                                strand10='+-'[s],strand39='+-'[mm39_side],bed_start39=int(q[k])+mm39_side,
                                plus_context=w[word],preferred='+-'[int(z[word,0]<0)],
                                dA=z[word,0],dTM=z[word,2],sample=gsm,valid=n,
                                **dict(zip(COUNT_FIELDS,col))))
    frame=pd.DataFrame(rows)
    write(frame,TAB/'example_counts.tsv.gz',float_format='%.12g')
    print(ref.to_string(index=False))
    print('rows',len(rows),'distinct CpGs',len(frame.drop_duplicates(['chrom','cg_start10'])))


if __name__=='__main__':main()
