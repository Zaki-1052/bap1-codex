# reviews/synthesis_recount/code/recount.py
"""Numerical check from portable inputs. Nothing under the primary investigation is imported."""
from itertools import product
from scipy import stats
from paths import *

def specifications():
    r=pd.read_parquet(D/'panel.parquet').set_index('row')
    t=allocations()
    by=read(V/'assignments.tsv')
    a=libraries().reset_index().set_index('sample_id')
    m=read(INV/'regulatory_dna/results/calibration_gain_quadratic.tsv').set_index('name')
    w=windows()
    assert not w.duplicated(['row','group','assignment']).any()
    for key,x in t.groupby(['group','fold','rot']):
        group,fold,rot=key
        assert abs(x.w.sum()-1)<1.e-12 and x.row.is_unique
        for sex in ['female','male']:
            s=a[(a.sex==sex)&(a.condition=='control')]
            ap=s.query("stage=='adult' and batch!=@fold+1").offset.item()
            ep=s[s.stage.eq('P12')&s.index.str.endswith(str(2-fold))].offset.item()
            assert a.loc[a.offset.eq(ap+4),'condition'].item()=='mutant'
            yield 'main',group,rot,ep,ap,x.row.to_numpy(),x.w.to_numpy()
    src=pd.read_parquet(INV/'masking/results/rematch_ub_6_windows.parquet',filters=[('scenario','=','read_only')])
    observed=0
    for key,x in w.groupby(['group','assignment']):
        group,assn=key
        sub=by[by.column.eq(assn)].iloc[0]
        ep=a.loc[sub.P12_control].offset
        ap=a.loc[sub.adult_control].offset
        assert ep+4==a.loc[sub.P12_mutant].offset and ap+4==a.loc[sub.adult_mutant].offset
        entry=m.loc['gain_quadratic_'+assn[1:3]+'_'+assn[-1]]
        assert entry.held_early==ep and entry.held_adult==ap
        assert not set(map(int,entry.selection.split(','))).intersection([ep,ap,entry.calibration_early,entry.calibration_adult])
        assert len({ep,ap,entry.calibration_early,entry.calibration_adult})==4
        f=src[(src.early==sub.early_screen)&(src.adult==sub.adult_screen)&(src.test_sex==sub.sex)&(src.arm==group)].set_index('site')
        target=f.loc[r.loc[x.row,'ref']]
        assert np.array_equal(target[['chrom','start']],r.loc[x.row,['chrom','start']])
        np.testing.assert_array_equal(target.weight,x.weight)
        observed+=len(x)
        yield 'raw_U',group,assn,ep,ap,x.row.to_numpy(),x.weight.to_numpy()
    assert observed==len(w)

def raw_values():
    chrom=pd.read_parquet(D/'panel.parquet').set_index('row').chrom.str[3:].astype(int)
    choices=list(specifications())
    contrasts=[]
    for zone in ['core','mid','outer','region','full']:
        dna=pd.read_parquet(D/f'dna_{zone}.parquet').set_index('row').astype(float)
        cg=dna[[f'{k}{j}' for j in range(16) for k in ['T','M','H']]].to_numpy()
        ch=dna[[k+'_'+g for k in ['CAC','CC'] for g in ['ctrl','mut']]].to_numpy()
        for panel,group,rot,early,adult,sites,wt in choices:
            ids=dna.index.get_indexer(sites)
            assert min(ids)>=0 and len(sites)==len(set(sites))
            # Re-evaluate the full data and each chromosome omission directly from per-site contributions.
            ss=chrom.loc[sites].to_numpy()
            cols=[early,early+4,adult,adult+4]
            profiles=cg[ids].reshape(-1,16,3)[:,cols,:]
            mask=np.arange(20)[:,None]!=ss[None,:]
            W=wt*mask
            W/=W.sum(1,keepdims=True)
            values=(W@profiles.reshape(len(sites),-1)).reshape(20,4,3)
            means=np.dstack([values,100*values[:,:,2]/(values[:,:,1]+values[:,:,2])])
            assert np.isfinite(means).all()
            ch_val=(W@(ch[ids])).reshape(20,2,2)
            d=means[:,1::2,:]-means[:,::2,:]
            shift=ch_val[:,:,1]-ch_val[:,:,0]
            for t,(stage,ctrl) in enumerate([('P12',early),('adult',adult)]):
                context=shift if t==1 else np.full_like(shift,np.nan)
                for drop in range(20):
                    contrasts.append((zone,panel,group,rot,stage,ctrl%4,drop,*d[drop,t],*context[drop]))
    return pd.DataFrame(contrasts,columns=['zone','panel','group','rot','stage','pair','drop','T','M','H','share','CAC','CC'])

def summarize(d):
    # Every prospective and historical fit gets equal weight *inside its measured pool pair*.
    keys=['panel','stage','zone','group','pair','drop']
    metrics=['T','M','H','share','CAC','CC']
    agg=d.groupby(keys)[metrics].mean()
    counts=d.groupby(keys).size().reset_index(name='n')
    assert counts.loc[counts.panel.eq('main'),'n'].eq(24).all()
    assert counts.loc[counts.panel.eq('raw_U'),'n'].eq(2).all()
    out=[]
    tests={'main':{'U':'U','A':'A','both':'both','neither':'neither','A_vs_U':'A-U',
                   'U_vs_neither':'U-neither','both_vs_A':'both-A','A_vs_neither':'A-neither',
                   'both_vs_U':'both-U','interaction':'both-U-A+neither'},
           'raw_U':{'Ac':'Ac','KR':'KR','KR_vs_Ac':'KR-Ac'}}
    zones=['core','mid','outer','region','full','core_minus_outer','core_minus_mid','mid_minus_outer']
    for panel,stage in product(['main','raw_U'],['P12','adult']):
        sm=agg.loc[panel,stage]
        for name,f in tests[panel].items():
            for zone in zones:
                split=zone.split('_minus_')
                v=sm.loc[split[0]]
                if len(split)>1:v=v-sm.loc[split[1]]
                # Explicit component algebra, independent of the primary grouping implementation.
                parts=f.replace('-','+-').split('+')
                A=sum((-1 if p.startswith('-') else 1)*v.loc[p.lstrip('-')] for p in parts)
                for m in metrics:
                    if m in ['CAC','CC'] and stage=='P12':continue
                    vals=A[m].unstack().sort_index().sort_index(axis=1)
                    assert vals.shape==(4,20) and np.isfinite(vals).all(axis=None)
                    center=vals.mean(axis=0)
                    effect=center[0]
                    se=stats.t.ppf(.975,18)*np.sqrt((18/19)*np.sum((center.iloc[1:]-center.iloc[1:].mean())**2))
                    z=vals[0].to_numpy()
                    if m in ['CAC','CC']:
                        label=m
                        # Four weight sets applied to the same adult genotype tracks. These are not pool observations.
                        z[:]=np.nan
                        sp=np.nan
                    else:
                        label=stage+'_'+m
                        sp=stats.t.ppf(.975,3)*stats.sem(z)
                    out.append((panel,name,zone,label,effect,effect-se,effect+se,effect-sp,effect+sp,*z))
    return pd.DataFrame(out,columns=['design','comparison','zone','outcome','effect','genome_lo','genome_hi','pool_lo','pool_hi','F1','F2','M1','M2'])

def main():
    versions()
    x=raw_values()
    d=summarize(x)
    write(d,'recount.tsv')
    old=read(D/'effects.tsv.gz')
    active=old.query("mask=='main' and spec=='group' and model=='control'").assign(design='main')
    legacy=old.query("mask=='windows' and spec=='raw_U' and model=='frozen'").assign(design='raw_U')
    k=['design','comparison','zone','outcome']
    ref=pd.concat([active,legacy])[d.columns].set_index(k).loc[d.set_index(k).index]
    diff=(ref-d.set_index(k)).abs()
    assert np.array_equal(ref.isna(),d.set_index(k).isna())
    assert len(diff)==1040
    print('Rows',len(d),'largest discrepancy by field\n',diff.max())
    assert diff.max().max()<5.e-6
    write(diff.reset_index(),'recount_discrepancies.tsv.gz')
    q=d.query("comparison in ('U_vs_neither','both_vs_A','A_vs_U','KR','Ac','KR_vs_Ac') and zone in ('core','mid','outer','core_minus_outer') and outcome in ('adult_T','CAC')")
    print(q.round(3).to_string(index=False))
    write(q,'key_estimates.tsv')
if __name__=='__main__':main()
