# reviews/gu_critique/compare.py
"""Recalculate summit contrasts over published and stricter joint grids."""
from collect import HERE,RING,VAL,SORTED,WHOLE,AUTO,read,write,np,pd
from scipy.stats import t


def means(sub,cols):
    assert len(sub)>0 and sub[cols].notna().all().all()
    allrows=sub[cols].to_numpy()
    obs=np.vstack([allrows.mean(axis=0),*[allrows[sub.chrom.ne(c)].mean(axis=0) for c in AUTO]])
    assert np.isfinite(obs).all()
    return obs


def summarize(data,cols,state,group,panel,support):
    splits=[f'early_only_{i}{j}' for i in [1,2] for j in [1,2]] if state=='early_only' else ['all']
    frames={};counts={}
    for code in ['gain','other']:
        frames[code]=[]
        counts[code]=[]
        for split in splits:
            v=data[data.ring_direction.eq(code)]
            if split!='all':v=v[v[split]]
            frames[code].append(means(v,cols))
            counts[code].append(len(v))
    for label in ['gain','other','gain_minus_other']:
        obs=np.mean(frames[label],axis=0) if label!='gain_minus_other' else np.mean(frames['gain'],axis=0)-np.mean(frames['other'],axis=0)
        for j,name in enumerate(['WT','a1','a2','dN']):
            raw=obs[:,j*2:j*2+2]
            base=obs[:,:2]
            contrasts=raw.mean(axis=1)-(base.mean(axis=1) if j else 0)
            h=t.ppf(.975,18)*np.sqrt((18/19)*np.sum((contrasts[1:]-contrasts[1:].mean())**2))
            pairs=raw[0][:,None]-(base[0][None,:] if j else 0)
            yield dict(support=support,panel=panel,state=state,group=label,material=group,measure=name,
                       n_gain_min=min(counts['gain']),n_gain_max=max(counts['gain']),
                       n_other_min=min(counts['other']),n_other_max=max(counts['other']),
                       value=contrasts[0],lo=contrasts[0]-h,hi=contrasts[0]+h,
                       pair_min=pairs.min(),pair_max=pairs.max())


def check(out):
    a=read(RING/'cross_gu.tsv.gz').query('region=="core"')
    v=read(VAL/'external_P39Gu.tsv.gz').query('window=="core" and panel=="ring" and state=="early_only"')
    for row in out.query('support=="sorted" and group!="gain_minus_other"').itertuples():
        if row.panel=='ring':
            z=a[(a.panel=='ring')&(a.direction==row.group)&(a.within=='any')]
        else:
            z=a[(a.panel=='ub')&(a.direction=='gain')&(a.within=='ring')&(a.stratum==row.group)]
        var='WT' if row.measure=='WT' else 'delta_'+row.measure
        np.testing.assert_allclose(row.value,z[var].item(),atol=1.e-5)
    for row in out.query('support=="sorted_Li"').itertuples():
        g='R_below' if row.group=='other' else 'R_gain'
        cat='comparison' if row.group=='gain_minus_other' else 'group'
        z=v[(v.group==g)&(v.measure=='Gu_'+row.measure)&(v.category==cat)]
        for f in ['value','lo','hi']:
            np.testing.assert_allclose(getattr(row,f),z[f].item(),atol=1.e-5)
    print('Matched all 16 original ring and ub effects and all 12 original valley levels or contrasts with both endpoints.')


def main():
    d=read(HERE/'summits.tsv.gz')
    records=[]
    assert d.i.notna().all() and not d.duplicated(['support','i']).any()
    for support,sub in d.groupby('support'):
        state='early_only' if support.endswith('_Li') else 'all'
        for panel,view in sub.groupby('panel'):
            if state=='early_only' and panel!='ring':continue
            if panel=='ub':assert view.ub_direction.eq('gain').all()
            materials=[('sorted',SORTED)]
            if support.startswith('joint'):materials.append(('whole',WHOLE))
            for material,cols in materials:
                records.extend(summarize(view,cols,state,material,panel,support))
    out=pd.DataFrame(records)
    check(out)
    print(out[out.support.str.startswith('joint')].round(3).to_string(index=False))
    write(out,HERE/'summit_effects.tsv',float_format='%.9g')


if __name__=='__main__':main()
