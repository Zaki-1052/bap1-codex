# investigations/contacts/code/mirror.py
"""Test early Hi-C preferences between equally distant genomic partners."""
from common import *
from axes import cohort,PC,UK,K3
from band25 import file25,D
import pyarrow as pa
import argparse
pa.set_cpu_count(1);pa.set_io_thread_count(1)

BANDS={'100_200':(4,8),'225_500':(9,20),'525_1000':(21,40),'1025_2000':(41,80)}
EARLY_MARKS={'eH':'P12_me3_response','eU':'P12_ub_response','eA':'P12_ac_response',
    'cH':'P12_me3_meanrank','cU':'P12_ub_meanrank','cA':'P12_ac_meanrank'}
EARLY_MAP={'eP':'P13_change','cP':'P13_meanpc'}
EARLY_DNA_MAP={'eT':'P12_total_response','eF':'P12_fraction_response',
               'cT':'P12_total_pooled','cF':'P12_fraction_pooled'}
OTHER={'aP':PC,'aU':UK,'aK':K3,'aAc':'adult_ac_response','aATAC':'adult_atac_response'}
BARCODE={f'{signal}{batch}':f'adult_{signal}_batch{batch}' for signal in ['total','fraction'] for batch in [1,2]}
FIELDS={**EARLY_MARKS,**EARLY_MAP,**EARLY_DNA_MAP,**OTHER,**BARCODE}
def mirror_file(age,scheme,subset):
    return CACHE/f'mirror_{age}_{scheme}_{subset}.parquet'

def preference(plus,minus):
    # O/E values are library means. Shrink the contrast lightly at low counts.
    return (plus-minus)/(plus+minus+.2)

def extract(age,method,subset):
    d=cohort()
    rows=[]
    for c in AUTOS:
        q=d.loc[d.chrom.eq(c)].copy()
        with np.load(file25(age,method,c)) as m:
            assert m['samples'].tolist()==SAMPLES
            tracks=m['observed_expected']
        select={'ctrl':[0,1,2],'mut':[3,4,5],'all':[0,1,2,3,4,5]}[subset]
        meas=tracks[:,:,select].mean(axis=2)
        n=len(meas)
        start=q.start.to_numpy()//25000
        assert start.max()<n
        xx=np.zeros((n,len(FIELDS)))
        xx[start,:]=q[list(FIELDS.values())].to_numpy(dtype=float)
        assert np.isfinite(xx).all()
        eligible=np.zeros(n,dtype=bool);eligible[start]=True
        x={'ix':q.index.to_numpy()}
        for band,(minimum,maximum) in BANDS.items():
            dd=np.arange(minimum,maximum+1)
            i=start[:,None]
            left=(i-dd).clip(0,n-1);right=(i+dd).clip(0,n-1)
            cp=meas[i,dd-1];cm=meas[left,dd-1]
            use=eligible[left]&eligible[right]&(i-dd>=0)&(i+dd<n)&np.isfinite(cp)&np.isfinite(cm)
            k=use.sum(axis=1)
            x[f'n_{band}']=k
            den=np.maximum(k,1)[:,None]
            pref=np.where(use,preference(cp,cm),0.).astype('float64')
            # Null shifts retain the same diagonal and the distribution of local
            # directionality. Missing contrasts at translated bins count as no preference.
            swap=(i+n//2)%n
            sm=meas[(swap-dd)%n,dd-1];sp=meas[swap,dd-1]
            remote=np.where(use&np.isfinite(sm)&np.isfinite(sp),preference(sp,sm),0.)
            # Moving a full 10 bins (250 kb) tests regional specificity of the contact source.
            mis=(i+10)%n
            mm=meas[(mis-dd)%n,dd-1];mp=meas[mis,dd-1]
            near=np.where(use&np.isfinite(mm)&np.isfinite(mp),preference(mp,mm),0.)
            x[f'strength_{band}']=np.nansum(np.where(use,(cp+cm)/2,0.),axis=1)/den[:,0]
            x[f'heterogeneity_{band}']=np.sum(pref**2,axis=1)/den[:,0]
            for j,key in enumerate(FIELDS):
                a=xx[left,j]
                b=xx[right,j]
                w=.5*(b-a)
                x[f'eq_{key}_{band}']=np.sum(.5*(a+b)*use,axis=1)/den[:,0]
                x[f'contact_{key}_{band}']=np.sum(pref*w,axis=1)/den[:,0]
                x[f'shift_{key}_{band}']=np.sum(near*w,axis=1)/den[:,0]
                x[f'null_{key}_{band}']=np.sum(remote*w,axis=1)/den[:,0]
            # Verify one full example per chromosome per band using scalar arithmetic,
            # including that the preference is exactly the increment over equal weights.
            first=np.flatnonzero(k==len(dd))
            if len(first):
                row=first[len(first)//2]
                for col in ['eH','fraction1','total2']:
                    j=list(FIELDS).index(col)
                    vals=[]
                    for dot in dd:
                        index=start[row]
                        low=xx[index-dot,j];high=xx[index+dot,j]
                        lc=meas[index-dot,dot-1]+.1
                        hc=meas[index,dot-1]+.1
                        vals.append((low*lc+high*hc)/(lc+hc))
                    np.testing.assert_allclose(np.mean(vals),x[f'eq_{col}_{band}'][row]+x[f'contact_{col}_{band}'][row],
                                               atol=1e-5,rtol=1e-5)
        rows.append(pd.DataFrame(x).set_index('ix'))
        print(c,len(q))
    tab=pd.concat(rows).sort_index()
    assert tab.index.tolist()==d.index.tolist() and np.isfinite(tab.to_numpy()).all()
    print(tab[[f'n_{b}' for b in BANDS]].describe())
    tab.to_parquet(mirror_file(age,method,subset),index=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('age',choices=AGES);p.add_argument('scheme',choices=['ice','raw'])
    p.add_argument('subset',choices=['ctrl','mut','all'])
    a=p.parse_args();info();extract(a.age,a.scheme,a.subset)
