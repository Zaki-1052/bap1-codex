# investigations/lineage/distance_check.py
"""The first atlas pipeline excluded coding TSSs. Repeat key tests after excluding all gene TSSs."""
from profiles import *
from regions import genes,distance_to_nearest
sys.path.insert(0,str(R/'investigations/specificity'))
import split as sp

def main():
    g=genes()
    x=inputs('anchors')
    d=distance_to_nearest(x,g)
    np.testing.assert_array_equal(distance_to_nearest(x,g[g.gene_type=='protein_coding']),x.tss_distance)
    assert np.all(d<=x.tss_distance)
    x['distance_all']=d
    x['strict']=x.primary&(d>2000)
    print('marker counts',len(x),x.primary.sum(),x.strict.sum())
    write(x[['chrom','center','ref_type','primary','tss_distance','distance_all','strict']],OUTL/'distance_check.tsv.gz')
    sel=x[x.primary].groupby('ref_type',dropna=False).agg(coding=('primary','size'),all_genes=('strict','sum')).reset_index()
    print(sel[sel.ref_type.isin(LINEAGE)].to_string())
    write(sel,OUTL/'distance_check_counts.tsv')
    v=inputs('near',SIGNAL).to_numpy(float)
    valid,dna=sp.multiple_regions(OUTPUT)
    assert dna.shape==(len(x),16,9)
    effects=[]
    for key in ['primary','strict']:
        for a,b in RATIOS:
            if not (a in PRIMARY and b in PRIMARY):continue
            i=x[key]&x.ref_type.eq(a)
            j=x[key]&x.ref_type.eq(b)
            contrast=np.log2(v[i].mean(axis=0)/v[j].mean(axis=0))
            for m,age,stat in assay_test(contrast,'signal'):
                effects.append(dict(mask=key,first=a,second=b,n1=i.sum(),n0=j.sum(),mark=m,age=age,**stat))
            u=i&valid;w=j&valid
            score=dna[u].mean(axis=0)-dna[w].mean(axis=0)
            for q,m in enumerate(['spatial_mc','spatial_hmc','spatial_sum']):
                for m,age,stat in assay_test(score[:,q+6],m):
                    effects.append(dict(mask=key,first=a,second=b,n1=u.sum(),n0=w.sum(),mark=m,age=age,**stat))
    e=pd.DataFrame(effects)
    z=e[e.mark.eq('ac')&e['mask'].eq('primary')]
    old=read(OUTL/'chromatin_effects.tsv.gz').query("mark=='ac' and subset=='primary' and method=='ratio'")
    joins=z.merge(old,left_on=['first','second','age'],right_on=['numerator','denominator','age'],validate='one_to_one')
    assert len(joins)==len(z)
    np.testing.assert_allclose(joins.delta_x,joins.delta_y,atol=2.e-8)
    write(e,OUTL/'distance_check_effects.tsv.gz')
    print(e[e.mark.eq('ac')].pivot_table(index=['first','second'],columns=['age','mask'],values='delta').round(3).to_string())
    # Repeat deciles in each cohort. Retain the pre-existing filter independent of the held-out ATAC.
    s,counts,values,signal=sp.get_data('lineage')
    keep=x.loc[valid&x.primary].reset_index(drop=True)
    assert np.array_equal(s.center,keep.center) and s.chrom.equals(keep.chrom)
    ans=[]
    for key in ['primary','strict']:
        normalized=counts[:,:,0]/sp.INDEX['unique'].to_numpy()[None,:]*1.e7
        for train,test in [sp.ORDER,sp.ORDER[::-1]]:
            mask=(sp.INDEX.collection_date==train).to_numpy()
            mut=sp.INDEX['gt'].eq('mut').to_numpy()
            cases=normalized[:,mask&mut].mean(axis=1)
            controls=normalized[:,mask&~mut].mean(axis=1)
            change=np.log2((cases+1)/(controls+1))
            ok=((cases+controls)/2>=10)&keep[key].to_numpy()
            ix=np.flatnonzero(ok)
            groups=pd.qcut(change[ok],10,labels=False)
            a=ix[groups==0];b=ix[groups==9]
            z=np.log2(normalized[a].mean(axis=0)/normalized[b].mean(axis=0))
            test_ratio=z[(~mask)&mut].mean()-z[(~mask)&~mut].mean()
            p,lo,hi=sp.contrast(values[a].mean(axis=0)-values[b].mean(axis=0))
            ans.append(dict(mask=key,train=train,test=test,n=ok.sum(),n_low=len(a),n_high=len(b),
                            spatial_hmc=p[7],low=lo[7],high=hi[7],test_atac=test_ratio))
    tab=pd.DataFrame(ans)
    print(tab.round(4).to_string())
    write(tab,OUTL/'distance_check_atac.tsv')

if __name__=='__main__':main()
