# reviews/integrated/matched_mixtures.py
"""Apply fixed matched weights to exactly shared CpGs in reference mixtures."""
from common import *
import sys
from itertools import product

HERE=Path(__file__).resolve().parent
REF=R/'reviews/mixture_critique'
REG=R/'investigations/regulatory_dna/results'
os.environ['REVIEW']=str(REF)
sys.path.insert(0,str(REF))
import measurements as mm
from map_tracks import AGES,MAPPED

SEED=273817
RNG=np.random.default_rng(SEED)
BOOT=np.vstack([np.ones(19,dtype=int),RNG.multinomial(19,np.full(19,1/19),size=5000)])
DESIGN=[('core','calibrated'),('common','normal'),('common','full'),('ub','rise')]


def youngest():
    proof=read(REF/'results/mapped_files.tsv').set_index('chrom')
    rows=[]
    for c in AUTO:
        src=MAPPED/f'{c}.npz'
        assert hash_file(src)==proof.at[c,'sha256']
        with np.load(src) as d,np.load(mm.RAW/'selected'/src.name) as b:
            grid=b['grid']
            np.testing.assert_array_equal(d['pos10'][grid],b['pos'])
            a=d['counts'][grid]
            assert d['ages'].tolist()==AGES and len(AGES)==2
            assert a.shape==(len(grid),2,2)
            rows.append(a)
    z=np.concatenate(rows)
    return mm.rates(z),z[:,:,1]


def contrast(data,w,chrom):
    n=len(data)
    assert n==len(w)==len(chrom) and np.isfinite(data).all()
    sums=np.column_stack([np.bincount(chrom-1,weights=w*z,minlength=19) for z in np.column_stack([np.ones(n),data]).T])
    result=BOOT@sums
    assert result[:,0].min()>0
    v=result[:,1:]/result[:,0,None]
    np.testing.assert_allclose(v[0],np.average(data,weights=w,axis=0),atol=1.e-9)
    return v


def run():
    q,libraries,index,y,_,_,all_lab=mm.site_data()
    atlas,_=mm.pools_by_type(index)
    bs,n=youngest()
    assert len(y)==len(atlas)==len(bs)==len(index)
    assert np.isfinite(y).all()
    print('matched loci',len(q),len(y),'classes',mm.TWELVE,flush=True)
    wbase=pd.read_parquet(REG/'gain_quadratic_main_weights.parquet',use_threads=False)
    wbase=wbase[wbase.contrast.eq('KR_vs_Ac')].copy()
    other=read(REG/'upward_ub_weights.tsv.gz')
    np.testing.assert_array_equal(other.chrom.str[3:].astype(int),q.chrom.iloc[other.site])
    np.testing.assert_array_equal(other.start,q.start.iloc[other.site])
    weights=pd.concat([wbase,other.assign(mode='ub',model='rise',case=other.arm.eq('case'))],ignore_index=True)
    keep=['early','adult','test_sex','direction','site','case','weight','model','mode']
    weights=weights[keep]
    assert not weights.duplicated(keep[:5]+['mode','model']).any()
    assert weights.direction.eq('gain').all()
    ref=read(REG/'gain_quadratic_main_assignments.tsv.gz')
    new=read(REG/'geography_screens.tsv.gz')
    ref=pd.concat([ref[ref.contrast.eq('KR_vs_Ac')],new[(new.scope=='rise')&(new.model=='Ub')].assign(mode='ub',model='rise')])
    ref=ref.set_index(['early','adult','test_sex','mode','model','arm'])
    levels=[];summary=[];screens=[]
    for mature,early in [(7,False),(7,True),(12,False),(12,True)]:
        labels=mm.TWELVE[:mature]+(AGES if early else [])
        data=np.column_stack([y,atlas[:,:mature],bs if early else bs[:,:0]])
        valid=np.isfinite(data).all(1)
        if early:valid&=n.min(1)>=5
        raw,scores=mm.per_window(index,data,valid)
        assert len(scores)==len(q)
        for mode,model in DESIGN:
            meta=dict(mature=mature,early_refs=early,mode=mode,model=model)
            values=[]
            for e,a,sex in product([1,2],[1,2],'FM'):
                u=weights[(weights['mode']==mode)&(weights.model==model)&(weights.early==e)&(weights.adult==a)&(weights.test_sex==sex)]
                assert u.weight.min()>0
                select=dict(**meta,suffix=e,screen_batch=a,held_sex=sex,held_batch=3-a)
                cols=[mm.ids(libraries,stage,num,gt)[int(sex=='M')] for stage,num in [('P12',3-e),('adult',3-a)] for gt in ['control','mutant']]
                groups=[]
                for case,name in [(True,'KR'),(False,'Ac')]:
                    z=u[u.case==case]
                    assert q['gain'+str(e)+str(a)].iloc[z.site].all()
                    assert q.arm.iloc[z.site].eq('A' if case else 'B').all() and np.isclose(z.weight.sum(),1.)
                    # Verify the full, unrestricted profile against the actual
                    # held-out DNA assignment before filtering to shared grids.
                    previous=ref.loc[e,a,sex,mode,model,'case' if case else 'other']
                    prior=z.weight.to_numpy()@all_lab[z.site][:,cols]
                    np.testing.assert_allclose(prior[[0,2]],previous[['total_P12_ctrl','total_adult_ctrl']].to_numpy(float),atol=1.e-5)
                    np.testing.assert_allclose(prior[3]-prior[2],previous.total_adult,atol=1.e-5)
                    z=z[raw[z.site]>0]
                    x=scores[z.site]
                    v=contrast(x[:,cols+list(range(16,16+len(labels)))],z.weight.to_numpy(),q.chrom.values[z.site])
                    groups.append(v)
                    levels.append(dict(**select,arm=name,mass=z.weight.sum(),windows=len(z),
                        effective=z.weight.sum()**2/(z.weight**2).sum(),dyads=raw[z.site].sum(),
                        **dict(zip(['P12_C','P12_M','adult_C','adult_M']+labels,v[0]))))
                k,r=groups
                both=k-r
                # Ac minus KR difference in genotype effects in the data.
                # Allow unrelated control and mutant mixture weights in every
                # assignment. Enforce the same weights across genomic locations.
                profiles=both[:,4:]
                if early:profiles=np.column_stack([profiles,both[:,0]])
                span=np.ptp(profiles,axis=1)
                observed=both[:,2]-both[:,3]
                extra=observed-span
                terms=['KR','Ac','Ac_minus_KR','control_KR_minus_Ac','range','excess']
                m=np.column_stack([k[:,3]-k[:,2],r[:,3]-r[:,2],observed,both[:,2],span,extra])
                np.testing.assert_allclose(m[:,1]-m[:,0],observed,atol=1.e-8)
                values.append(m)
                ns=labels+(['P12_C'] if early else [])
                screens.append(dict(**select,highest=ns[np.argmax(profiles[0])],lowest=ns[np.argmin(profiles[0])],
                         **dict(zip(terms,m[0]))))
            z=np.stack(values)
            for j,name in enumerate(terms):
                obs=z[:,:,j].mean(0)
                lo,hi=np.quantile(obs[1:],[.025,.975])
                summary.append(dict(**meta,term=name,mean=obs[0],lo=lo,hi=hi,smallest=z[:,0,j].min(),largest=z[:,0,j].max()))
            print(meta,np.round(z[:,0,:].mean(0),3),flush=True)
    write(pd.DataFrame(levels),HERE/'matched_reference_levels.tsv',float_format='%.11g')
    write(pd.DataFrame(screens),HERE/'matched_reference_screens.tsv',float_format='%.11g')
    write(pd.DataFrame(summary),HERE/'matched_reference.tsv',float_format='%.11g')


if __name__=='__main__':run()
