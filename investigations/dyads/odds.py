# investigations/dyads/odds.py
"""Test the same-site relative abundance shift across windows and between independent library subsets."""
from contrasts import *

ARMS={'P12':(range(4),range(4,8)),'adult':(range(8,12),range(12,16)),
      'control_age':(range(4),range(8,12)),'mutant_age':(range(4,8),range(12,16))}


def calc(gram,cases0,cases1):
    i=np.array(cases0)*2
    j=np.array(cases1)*2
    assert not set(i).intersection(j)
    def product(a,b):
        return gram[...,a[:,None],b[None,:]].mean(axis=(-2,-1))
    mh=product(i,j+1)
    hm=product(i+1,j)
    hh=product(i+1,j+1)
    mm=product(i,j)
    assert np.min([mh,hm,hh,mm])>0
    ss=mh+hm+hh+mm
    weighted=np.log2((mh+hh)*(mh+mm)/((hm+hh)*(hm+mm)))
    return dict(logOR=np.log2(mh/hm),weighted_logOR=weighted,share=100*(mh-hm)/ss,
                MH=mh,HM=hm,HH=hh,MM=mm,SS=ss)


def estimate(values):
    data={}
    for col,y in values.items():
        for key,number in interval(y).items():
            data[col if key=='value' else col+'_'+key]=number
    return data


def difference(core,flank):
    return {m:core[m]-flank[m] for m in ['logOR','weighted_logOR','share']}


def main():
    meta,z=load('fractions')
    results=[];diff=[];pairs=[];cv=[];stored={}
    for hdr,mean,book in groups(meta,z):
        if hdr['series']!='all':continue
        H=book['site']
        for name,(a,b) in ARMS.items():
            out=calc(H,a,b)
            info={**hdr,'contrast':name}
            results.append({**info,**estimate(out)})
            if hdr['window']=='body':continue
            group=(hdr['panel'],name)
            stored.setdefault(group,{})[hdr['window']]=(hdr,H,out)
    for (panel,stage),grp in stored.items():
        a,b=ARMS[stage]
        h1,G1,c=grp['core']
        h2,G2,f=grp['flank']
        head=dict(panel=panel,contrast=stage,n_core=h1['n'],n_flank=h2['n'])
        comp=difference(c,f)
        row={**head,**estimate(comp)}
        # These matched comparisons use the same sex; in adults also the same batch.
        # P12 comparisons of equally numbered replicates are diagnostic only.
        diagnostic=[]
        for i,j in product(a,b):
            g=calc(G1[0],[i],[j])
            h=calc(G2[0],[i],[j])
            diag=dict(**head,control=BIO.sample_id[i],test=BIO.sample_id[j],matched=i%4==j%4,
                      core=g['logOR'],flank=h['logOR'],**difference(g,h))
            pairs.append(diag)
            if diag['matched']:diagnostic.append(diag)
        for k in ['core','flank','logOR','weighted_logOR','share']:
            y=np.array([r[k] for r in diagnostic])
            t=student.ppf(.975,3)*y.std(ddof=1)/2
            row.update({k+'_paired':y.mean(),k+'_p_lo':y.mean()-t,k+'_p_hi':y.mean()+t,
                        k+'_pair_min':y.min(),k+'_pair_max':y.max()})
        diff.append(row)
        if stage!='adult':continue
        for train in [1,2]:
            ia=np.array(a)
            ib=np.array(b)
            use=BIO.batch.to_numpy()[ia]==train
            assert (BIO.batch.to_numpy()[ib]==train).tolist()==use.tolist() and use.sum()==2
            # Estimate at flanks of one batch, score cores from the other. The discrepancy
            # needs no per-dyad denominator and is scaled by the total product.
            g=calc(G1,ia[~use],ib[~use])
            h=calc(G2,ia[use],ib[use])
            offset=h['logOR']
            discrepancy=100*(g['MH']-g['HM']*np.exp2(offset))/g['SS']
            scores=dict(core=g['logOR'],flank=offset,gap=g['logOR']-offset,
                        raw=g['share'],discrepancy=discrepancy)
            cv.append({**head,'training_flank_batch':train,**estimate(scores)})
    for name,rows in [('odds',results),('odds_windows',diff),('odds_pairs',pairs),('odds_transfer',cv)]:
        write(pd.DataFrame(rows),TAB/(name+'.tsv'),float_format='%.11g')
    d=pd.DataFrame(diff)
    keep=['atac_gain','atac_loss','atac_other','ub_gain','ub_loss','ac_gain','ac_loss','ring_gain',
          'me3_gain','me3_loss','frank_Early','frank_Late','frank_Both']
    print(d.loc[d.contrast.eq('adult')&d.panel.isin(keep),['panel','core_paired','flank_paired','logOR','logOR_lo','logOR_hi',
          'logOR_paired','logOR_p_lo','logOR_p_hi','weighted_logOR','share']].round(3).to_string(index=False))
    check=read(TAB/'share_dyads.tsv')
    joint=pd.DataFrame(results).merge(check,on=['panel','window','contrast'],validate='one_to_one')
    np.testing.assert_allclose(joint.share,joint.value,atol=1.e-7)
    print('matched independent shares',len(joint))


if __name__=='__main__':main()
