# investigations/polycomb/code/zic_sides.py
"""Within-library comparisons at the Zic locus, including alternative TSSs and neighboring controls."""
from zic_contacts import *
from pif_test import age_effects
from zic_locus import CENTERS
from measure import cgrates
import statsmodels.api as sm

REGIONS=['P7_90698','P7_91130','P7_91957','P7_90827','P7_91548']
def summarize():
    r=read(TAB/'zic_contact_libraries.tsv.gz')
    t=r[r.anchor=='Zic_TSS'].copy()
    rows=[]
    for scheme in METHODS:
        for flank in [0,1]:
            for measure in ['log_oe','log_preference','log_fixed_bait']:
                q=t[t.scheme.eq(scheme)&t.flank.eq(flank)]
                x=q.pivot(index=['age','sample'],columns='partner',values=measure)
                x=x.loc[pd.MultiIndex.from_product([AGES,SAMPLES])]
                for k in ['P7_90698','P7_91130','P7_90827','P7_91548','Gm29478_TSS','summits']:
                    ref='P7_91957'
                    y=(x[k]-x[ref]).to_numpy().reshape((2,6))
                    rows.append(dict(scheme=scheme,flank=flank,view='both',measure=measure,a=k,b=ref,**age_effects(y)))
    return rows

def alternative(rows):
    # Compare each annotated Zic gene start separately and the highest normal CAGE window.
    s=read(TAB/'cage_sources.tsv')
    summed=[]
    for r in s.itertuples():
        q=read(RET/'cage'/(r.Tag+'.tsv.gz'))
        z=q[q.start.between(91362000,91390000)]
        for strand,n in [('+','Zic4'),('-','Zic1')]:
            a=z[z.strand==strand].copy()
            a['bin']=a.start//100*100
            peak=a.groupby('bin').reads.sum().sort_values(ascending=False)
            summed.append([r.Tag,r.age,n,peak.index[0],int(peak.iloc[0]),peak.iloc[0]/r.total*1e6])
    write(pd.DataFrame(summed,columns=['sample','days','gene','top_100bp','reads','tpm']),TAB/'zic_cage_top.tsv')
    sets=p7()
    metas={(age,method):metadata(age,method) for age in AGES for method in METHODS}
    valid=np.logical_and.reduce([x.valid.to_numpy() for x,_ in metas.values()])
    for scheme in METHODS:
        for flank in [0,1]:
            for view in ['Zic4','Zic1']:
                # Zic4's alternative 91,368,366 and Zic1's 91,365,809 share a contact bin.
                assert CENTERS['Zic4_alt']//RES==CENTERS['Zic1']//RES
                anchor=neighborhood(np.array([CENTERS[view]//RES]),flank)
                totals=[]
                for age in AGES:
                    for sample in SAMPLES:
                        raw=offmap(age,sample)
                        x,f=metas[age,scheme]
                        weight=x[sample+'_weight'].to_numpy()
                        expected=f[f['sample']==sample].sort_values('distance_bp').expected.to_numpy()
                        parts=[]
                        for k in REGIONS[:3]:
                            p,good,ctrl,ok,bfixed,okb=pair_sets(anchor,neighborhood(sets[k],flank),valid)
                            assert good.all()
                            t,_=signal(p,good,weight,expected,raw)
                            a,_=signal(ctrl,ok,weight,expected,raw)
                            b,_=signal(bfixed,okb,weight,expected,raw)
                            v=t.mean()
                            parts.append([v,v/np.nanmean(a,axis=1).mean(),v/np.nanmean(b,axis=1).mean()])
                        totals.append(parts)
                vals=np.log2(np.array(totals))
                assert np.isfinite(vals).all()
                for j,measure in enumerate(['log_oe','log_preference','log_fixed_bait']):
                    for i,k in enumerate(REGIONS[:2]):
                        y=(vals[:,i,j]-vals[:,2,j]).reshape(2,6)
                        rows.append(dict(scheme=scheme,flank=flank,view=view,measure=measure,a=k,b=REGIONS[2],**age_effects(y)))
    d=pd.DataFrame(rows)
    write(d,TAB/'zic_contact_sides.tsv')
    print(d.query("flank==1 and scheme=='ice' and measure=='log_oe'")[['view','a','b','early_effect','adult_effect','adult_low','adult_high','difference','difference_low','difference_high']].round(3).to_string(index=False))

def difference(z,g,b):
    # Observations are within-library paired locations. Library pairing across genotypes is not assumed.
    assert np.isfinite(z).all() and z.ndim==1
    gt=np.array(g)=='mut'
    if np.unique(b).size>1:
        x=np.c_[pd.get_dummies(b,dtype='float64').to_numpy(),gt]
        fit=sm.OLS(z,x).fit()
        delta,se,df=fit.params[-1],fit.bse[-1],fit.df_resid
    else:
        v=[]
        for sel in [~gt,gt]:
            assert sel.sum()>1
            v.append(z[sel].var(ddof=1)/sel.sum())
        delta=z[gt].mean()-z[~gt].mean()
        v=np.asarray(v)
        se=np.sqrt(v.sum())
        df=v.sum()**2*(gt.sum()-1)/(v@v) if v.sum() else np.nan
    half=st.t.ppf(.975,df)*se
    return [len(z),z[~gt].mean(),z[gt].mean(),delta,delta-half,delta+half,se,df]

def marks():
    q=read(TAB/'zic_tracks.tsv.gz')
    q=q[q.region!='tile'].set_index('region',verify_integrity=True)
    y=LIB[LIB.role=='primary']
    stats=[]
    cols=['n','ctrl','mut','delta','low','high','se','df']
    for first in REGIONS[:2]+REGIONS[3:]+['ABC_90693_2000','Gm29478_2000','Gm28703_2000','Zic4_alt_2000']:
        second=REGIONS[2]
        for (mark,age),d in y.groupby(['mark','stage']):
            a=q.loc[first,d.track].to_numpy(float)
            b=q.loc[second,d.track].to_numpy(float)
            for label,v in [('log1p',np.log2(1+a)-np.log2(1+b)),('native',a-b)]:
                stats.append([first,second,mark,age,label,*difference(v,d.condition,d.batch)])
        v=cgrates(q.loc[[first,second]])[0]-cgrates(q.loc[[first,second]])[1]
        qc=qc_samples()
        for age,t in qc.groupby('stage'):
            batches=t.sex+'_'+t.sample_id.str.endswith('B2').astype(str)
            gt=t.condition.replace({'control':'ctrl','mutant':'mut'})
            for mark,u in [('mc',v[:,0]),('hmc',v[:,1]),('total',v.sum(axis=1))]:
                stats.append([first,second,mark,age,'fraction',*difference(u[t.index],gt,batches)])
    z=pd.DataFrame(stats,columns=['region','ref','mark','age','measure',*cols])
    write(z,TAB/'zic_mark_sides.tsv')
    print(z.query("region=='P7_90698' and age=='adult' and measure!='native'")[['mark','n','ctrl','mut','delta','low','high']].round(3).to_string(index=False))

def strand():
    src=R/'investigations/rna/tables'
    x=read(src/'adult_inferred_integer_counts.tsv').set_index('gene_symbol')
    match=read(src/'adult_workbook_te_library_matches.tsv').set_index('public_name')
    assert match.mutual_best.all() and match.workbook_sample.is_unique
    d=read(TAB/'zic_rna_counts.tsv')
    d['wb']=[x.loc[e.gene,match.loc[e.sample,'workbook_sample']] for e in d.itertuples()]
    d['either']=d.body+d.opposite
    q=[]
    for gene,y in d.groupby('gene'):
        for z in ['body','opposite','either','exon']:
            u=y[z]
            r=st.pearsonr(u,y.wb).statistic if u.nunique()>1 else np.nan
            q.append([gene,z,len(y),y.wb.mean(),u.mean(),r,np.abs(y.wb-u).mean(),np.sqrt(((y.wb-u)**2).mean())])
    z=pd.DataFrame(q,columns=['gene','strand','n','workbook','raw','pearson','mae','rmse'])
    write(d,TAB/'zic_rna_wb.tsv')
    write(z,TAB/'zic_strand_check.tsv')
    print(z.query("gene in ['Zic1','Zic4','Gm28652']").round(2).to_string(index=False))

if __name__=='__main__':
    alternative(summarize())
    marks()
    strand()
