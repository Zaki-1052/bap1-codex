# investigations/long_genes/adjacent.py
"""Locality test on the same masked trans-contact data by long gene and library."""
from signatures import rescale,metrics,support
from evidence import TAB,KEEP,read,write,LABS,np,pd,hash_file,Assay,contact_values

FILES={'lab100':'8e118af1e9756d3776960e4a880a7a0b6e5cebfdb1bb2302397a8e7bc60d2aec',
       'lab25':'c858363c742ff4691fa8a0cbdb1ff2f39487c540e4fabfd91cf4af391a996105'}
PARTNERS=['enh','gene','enh_gene','raw_enh','raw_gene','raw_enh_gene']
ADULT=LABS[6:]


def aggregate(z,gids):
    frame=z[z.gid.isin(gids)&z['sample'].isin(ADULT)]
    key=pd.MultiIndex.from_product([gids,ADULT],names=['gid','sample'])
    data={}
    for label,parts,width in [('body',['body'],None),('mid',['up400','down400'],600000),
                              ('far',['up1000','down1000'],1000000)]:
        subset=frame[frame.part.isin(parts)]
        assert len(subset)==len(key)*len(parts)
        assert not subset.duplicated(['gid','sample','part']).any()
        sums=subset.groupby(['gid','sample']).sum(numeric_only=True).loc[key]
        usable=(sums.frac if width is None else sums.covered_bp/width).to_numpy().reshape(-1,6)
        np.testing.assert_allclose(usable,np.tile(usable[:,[0]],(1,6)))
        assert usable.max()<=1 and usable.min()>=0
        raw=contact_values(sums)
        data[label]=dict(coverage=usable[:,0],**{k:raw[k].to_numpy().reshape(-1,6) for k in PARTNERS})
    return data


def run():
    selected=read(TAB/'lab100_weights.tsv.gz').query("primary!=0")
    info=read(TAB/'lab100_genes.tsv.gz').set_index('gid').loc[selected.gid]
    assert (info.panel.eq('Brd').sum(),info.panel.eq('Etv').sum())==(65,33)
    history={};full=[];profiles=[];assignment=[];counts=[]
    for tag,h in FILES.items():
        f=KEEP/(tag+'.parquet')
        assert hash_file(f)==h
        print(tag,h,flush=True)
        z=pd.read_parquet(f,use_threads=False)
        result=aggregate(z,selected.gid)
        lab=read(TAB/f'{tag}_genes.tsv.gz').set_index('gid').loc[selected.gid]
        for k in PARTNERS:
            val=result['body'][k]
            np.testing.assert_allclose(val[:,3:].mean(1)-val[:,:3].mean(1),lab['adult_'+k+'_diff'],atol=1.e-9)
        history[tag]=result
    elig=read(TAB/'resolution_support.tsv.gz')
    common=elig.lab100_main&elig.lab25_main&elig.panel.isin(['Brd','Etv'])
    np.testing.assert_array_equal(elig.gid[common],selected.gid)
    print('common',common.sum(),'extra at 25 kb', (elig.lab25_main&~elig.lab100_main&elig.panel.isin(['Brd','Etv'])).sum())
    for region in ['mid','far']:
        valid=np.ones(len(info),bool)
        for tag,res in history.items():
            for place in ['body',region]:
                valid&=(res[place]['coverage']>=.5)
                for k in PARTNERS:valid&=np.isfinite(res[place][k]).all(1)
                counts.append(pd.DataFrame(dict(resolution=tag,test=region,place=place,gid=info.index,
                    fraction=res[place]['coverage'],panel=info.panel.values)))
        for tag,data in history.items():
            # The 25 kb comparison has extra eligible genes. Start from
            # the shared set and hold the 100 kb selection and weights fixed.
            samples=read(TAB/'lab100_rotation_samples.tsv.gz')
            rotations=read(TAB/'lab100_rotation_weights.tsv.gz').set_index('gid').loc[info.index]
            check=read(TAB/'resolution_rotations.tsv.gz')
            prior=check[(check.subset=='shared')&(check.train=='lab100')&(check.evaluate==tag)]
            for k in PARTNERS:
                a=data['body'][k]
                b=data[region][k]
                for arm,values in [('body',a),('flank',b),('body_minus_flank',a-b)]:
                    meta=dict(resolution=tag,flank=region,partner=k,region=arm)
                    q=Assay(k,'adult','adult','log2',ADULT,[0]*3+[1]*3,np.ones((6,1)),values)
                    use=values[valid]
                    for rule in ['primary','external']:
                        w=rescale(selected[rule].values[valid])
                        stats=q.estimate(w@use)
                        spread=metrics(w,q.change[valid],info.chrom.to_numpy()[valid])
                        np.testing.assert_allclose(stats['estimate'],spread['summary'])
                        full.append(dict(**meta,adjustment=rule,**stats,**spread,**support(w)))
                        for name,v in zip(ADULT,w@use):
                            profiles.append(dict(**meta,adjustment=rule,sample=name,value=v))
                    for j,m in samples[samples.measure=='enh'].groupby('run'):
                        m=m.set_index('sample').loc[ADULT]
                        c,d=[m.role.eq(key).to_numpy() for key in ['control','case']]
                        assert c.sum()==d.sum()==2 and c[:3].sum()==d[3:].sum()==2
                        if arm=='body':
                            p=prior[(prior.rotation==j)&(prior.metric==k)]
                            full_effect=rotations[f'rotation_{j}'].values@(a[:,d].mean(1)-a[:,c].mean(1))
                            np.testing.assert_allclose(full_effect,p.effect.item(),atol=1.e-8)
                        w=rescale(rotations[f'rotation_{j}'].values[valid])
                        stats=metrics(w,use[:,d].mean(1)-use[:,c].mean(1),info.chrom.to_numpy()[valid])
                        assignment.append(dict(**meta,rotation=j,**stats,**support(w)))
    a=pd.DataFrame(full)
    b=pd.DataFrame(assignment)
    keys=['resolution','flank','partner']
    for frame,measure,columns in [(a,'estimate',['adjustment']),(b,'summary',['rotation'])]:
        s=frame.pivot(index=keys+columns,columns='region',values=measure)
        np.testing.assert_allclose(s.body-s.flank,s.body_minus_flank,atol=1.e-9)
    summary=b.groupby(keys+['region'],as_index=False).agg(mean=('summary','mean'),lo=('summary','min'),
         hi=('summary','max'),n1=('n1','min'),n0=('n0','min'),ess1=('ess1','min'),ess0=('ess0','min'),n=('rotation','size'))
    assert summary.n.eq(24).all()
    for key,table in [('coverage',pd.concat(counts)),('effects',a),('libraries',pd.DataFrame(profiles)),
                       ('rotations',b),('summary',summary)]:
        write(table,TAB/f'neighbor_{key}.tsv.gz',float_format='%.10g')
    show=summary[~summary.partner.str.startswith('raw')]
    print(show.pivot(index=['resolution','flank','partner','n1','n0'],columns='region',values='mean').round(4).to_string())


if __name__=='__main__':run()
