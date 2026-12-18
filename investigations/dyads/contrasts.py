# investigations/dyads/contrasts.py
"""Estimate coincidence in disjoint pools, the regional part, and finer-scale components."""
from moments import *
from itertools import product
from scipy.stats import t as student

Z=np.eye(16)
PAIR=Z[12:16]-Z[8:12]  # F1, F2, M1, M2, each contrast within batch and sex.
BATCH=np.stack([PAIR[::2].mean(0),PAIR[1::2].mean(0)])
SEX=np.stack([PAIR[:2].mean(0),PAIR[2:].mean(0)])
ALL=PAIR.mean(0)
EARLY=(Z[4:8]-Z[:4]).mean(0)
DEV=Z[8:12].mean(0)-Z[:4].mean(0)
CTRL=Z[8:12].mean(0)
ADULT=Z[12:16].mean(0)


def symmetric(a,b,disjoint=True):
    if disjoint:assert np.all(a*b==0)
    return (np.outer(a,b)+np.outer(b,a))/2


def matrices():
    """Contrast-weight matrices on 16 biological library measurements of each mark."""
    k={'adult_batch':symmetric(*BATCH),'adult_sex':symmetric(*SEX),
       'adult_shared':symmetric(ALL,ALL,False),'P12_shared':symmetric(EARLY,EARLY,False),
       'early_late':symmetric(ALL,EARLY)}
    # Use all 16 ways to choose one pool from each sex and genotype for the early fold.
    pair=[]
    for choice in product([0,1],repeat=4):
        i=np.arange(0,8,2)+np.array(choice)
        u,v=Z[i],Z[np.setdiff1d(np.arange(8),i)]
        a,b=u[2:].mean(0)-u[:2].mean(0),v[2:].mean(0)-v[:2].mean(0)
        c,d=Z[[8,10]].mean(0)-u[:2].mean(0),Z[[9,11]].mean(0)-v[:2].mean(0)
        assert np.array_equal((a+b)/2,EARLY) and np.array_equal((c+d)/2,DEV)
        pair.append([symmetric(a,b),symmetric(c,d),symmetric(BATCH[0]-a,BATCH[1]-b),
                     (symmetric(c,BATCH[1])+symmetric(d,BATCH[0]))/2])
    for name,m in zip(['P12_split','control_ages','interaction','age_late'],np.mean(pair,axis=0)):
        k[name]=m
    # Individual cross-batch contrasts are diagnostics, not four independent experiments.
    for i,j in product([0,2],[1,3]):
        k[f'adult_pair_{i}_{j}']=symmetric(PAIR[i],PAIR[j])
    assert np.allclose(k['adult_batch'],np.mean([v for key,v in k.items() if 'adult_pair' in key],axis=0))
    # Technical diagnostic. Compose the between-batch difference independently in control and mutant.
    k['batch_contrast']=symmetric((Z[[9,11]]-Z[[8,10]]).mean(0),(Z[[13,15]]-Z[[12,14]]).mean(0))
    # Reverse one or both sex directions within each batch.
    for key,choice in [('female_flip',[-1,-1,1,1]),('B1_F_flip',[-1,1,1,1]),('B2_F_flip',[1,-1,1,1])]:
        change=PAIR*np.array(choice)[:,None]
        k[key]=symmetric(change[::2].mean(0),change[1::2].mean(0))
    for key,m in k.items():
        assert np.allclose(m.sum(axis=0),0)
        if 'shared' not in key:assert np.diag(m).tolist()==[0.]*16
    return k


CONTRAST=matrices()
COEFFICIENTS=np.stack(list(CONTRAST.values())).reshape(len(CONTRAST),-1)


def aggregate(H):
    """Each output is a cross-pool mean product in squared percentage points."""
    assert H.shape[-2:]==(32,32)
    # Input sample-major, two interleaved modifications.
    mats=np.stack([H[...,::2,::2],H[...,1::2,1::2],H[...,::2,1::2]],axis=-3)
    y=mats.reshape(*mats.shape[:-2],256)@COEFFICIENTS.T
    m,h,mh=np.moveaxis(y,-2,0)
    s=m+h+2*mh
    norm=np.sqrt(np.maximum(0,m)*np.maximum(0,h))
    align=np.divide(mh,norm,where=norm>0,out=np.full_like(mh,np.nan))
    return {'M2':m,'H2':h,'MH':mh,'S2':s,'cosine':align}


def omit(z):
    s=z.sum(axis=0)
    return np.concatenate([s[None],s-z],axis=0)


def interval(y):
    u=y[1:]
    h=student.ppf(.975,18)*np.sqrt((18/19)*((u-u.mean(axis=0))**2).sum(axis=0))
    return dict(value=y[0],lo=y[0]-h,hi=y[0]+h,omit_min=np.min(u,axis=0),omit_max=np.max(u,axis=0))


def load(mode):
    meta=read(TAB/f'{mode}_matrix.tsv.gz',dtype={'metric':str})
    assert set(meta.chrom)==set(AUTO)
    packed={}
    for chrom,j in meta.groupby('chrom'):
        file=TMP/mode/f'{chrom}.npz'
        assert j.digest.unique().tolist()==[hash_file(file)]
        with np.load(file) as z:packed[chrom]={k:z[k] for k in ['mean','gram']}
    return meta,packed


def groups(meta,packed):
    for key,t in meta.groupby(['panel','window','series']):
        panel,window,series=key
        book={}
        for metric,u in t.groupby('metric'):
            v=u.set_index('chrom').loc[AUTO]
            assert len(v)==len(AUTO)
            raw=np.stack([packed[r.Index][r.kind][r.offset] for r in v.itertuples()])
            weights=omit(v.n.to_numpy())
            book[metric]=omit(raw)/weights.reshape(len(weights),*([1]*(raw.ndim-1)))
        assert t.groupby('chrom').n.nunique().max()==1
        assert t.groupby('chrom').n_site.nunique().max()==1
        header=dict(panel=panel,window=window,series=series,n=weights[0],n_site=v.n_site.sum(),n_input=v.n_input.sum())
        mean=book.pop('mean')
        grand=mean[:,:,None]*mean[:,None,:]
        book['across']=book['site']-grand
        if series=='dyad_weighted':
            prior=grand
            names=[]
            for metric in list(map(str,SCALES))+['site']:
                names.append('to_'+metric)
                book[names[-1]]=book[metric]-prior
                prior=book[metric]
            np.testing.assert_allclose(sum(book[m] for m in names),book['across'],rtol=1.e-9,atol=1.e-8)
        else:
            book['within']=book['site']-book['locus']
            book['between']=book['locus']-grand
            if series=='multi':
                book['site_minus_other']=book['site']-book['other']
        yield header,mean,book


def main():
    parser=ArgumentParser()
    parser.add_argument('--mode',default='fractions',choices=['fractions'])
    args=parser.parse_args()
    meta,packed=load(args.mode)
    products=[]
    scores=[]
    omissions=[]
    for header,mean,book in groups(meta,packed):
        for j,s in enumerate(BIO.itertuples()):
            scores.append({**header,'library':s.sample_id,'stage':s.stage,'batch':s.batch,'sex':s.sex,
                           'condition':s.condition,'mc':mean[0,2*j],'hmc':mean[0,2*j+1]})
        for component,H in book.items():
            stat=aggregate(H)
            stats={metric+('' if k=='value' else '_'+k):values
                   for metric,s in stat.items() for k,values in interval(s).items()}
            for ix,key in enumerate(CONTRAST):
                row=dict(**header,component=component,split=key)
                products.append({**row,**{k:val[ix] for k,val in stats.items()}})
                if key in ['adult_batch','P12_split']:
                    for j,c in enumerate(AUTO,1):
                        omissions.append({**row,'omitted':c,**{k:val[j,ix] for k,val in stat.items()}})
    d=pd.DataFrame(products)
    for name,values in [('products',d),('libraries',pd.DataFrame(scores)),('omissions',pd.DataFrame(omissions))]:
        write(values,TAB/f'{args.mode}_{name}.tsv.gz',float_format='%.10g')
    print(d.query("panel in ['genes','grid','atac_loss','atac_gain','P20_Q1','P20_Q5','ring_gain','ub_gain'] and "
                  "series!='multi' and split=='adult_batch' and component not in ['across','between']")[
          ['panel','window','series','component','n','n_site','M2','H2','MH','MH_lo','MH_hi','S2','cosine']].round(3).to_string(index=False))


if __name__=='__main__':main()
