# investigations/state_mixture/code/audit_response.py
"""Independent endpoint recount, group reconstruction and descriptive held-out DNA readout."""
from common import *
from time import monotonic
from effects import stat


def check_all(x):
    old = bulk_counts()
    table = bulk()
    result = []
    timer = monotonic()
    for j,sample in enumerate(table.itertuples()):
        y = parquet(relocated(sample.file),['ch','left','span','mapq'])
        z = np.zeros(len(x),dtype='i8')
        unique = 0
        for c,group in y.groupby('ch',sort=False):
            # Independent deduplication without relying on quality or endpoint sorting.
            f = group.loc[group.mapq.ge(30),['left','span']].drop_duplicates()
            start = f.left.to_numpy('i8')
            end = start+f.span.to_numpy('i8')
            ids = np.flatnonzero(x.chrom.eq('chr'+str(c)))
            boundaries = x.center.to_numpy()[ids]
            assert np.all(np.diff(boundaries)>500)
            for pos in [start+4,end-5]:
                # First center whose interval could contain the shifted insertion.
                bucket = np.searchsorted(boundaries,pos-250)
                keep = bucket<len(boundaries)
                found = bucket[keep]
                include = np.abs(pos[keep]-boundaries[found])<=250
                z[ids] += np.bincount(found[include],minlength=len(ids))
            unique += len(f)
        assert unique==sample.unique
        np.testing.assert_array_equal(z,old[:,j])
        result.append(dict(library=sample.name,n=len(x),identical=int((z==old[:,j]).sum()),
                           unique_fragments=unique,counts=z.sum(),clear=z[x.clear].sum(),
                           anchor=z[x.clear&x.away].sum(),elapsed=monotonic()-timer))
        print(sample.name,len(x),unique,z.sum(),round(monotonic()-timer,2),flush=True)
    write(pd.DataFrame(result),'endpoint_recount.tsv')


def independent_membership(x):
    age = parquet(A/'windows.parquet')
    assert np.array_equal(age.flag_both,
            age.k4_d.gt(.5)&age.k4_pool.ge(10)&age.ring_d.gt(.5)&age.ring_pool.ge(10))
    assert np.array_equal(age.flag_ac_loss,age.ac_d.lt(-.5)&age.ac_pool.ge(10))
    assert np.array_equal(age.flag_neither,
            ~(age.k4_d.gt(.5)&age.k4_pool.ge(10))&~(age.ring_d.gt(.5)&age.ring_pool.ge(10)))
    loc = x.reset_index().set_index('order').loc[age.cre_order].reset_index()
    assert np.array_equal(loc.chrom,age.chrom)
    assert np.array_equal(np.abs(loc.center-age.center),age.cre_distance)
    assert loc.clean.all()
    ids = parquet(OUT/'panels.parquet')
    descriptors = []
    calculated = []
    data = bulk_counts()
    denom = data[x.clear&x.away].mean(0)
    for code in ['11','22']:
        key='screen'+code
        np.testing.assert_array_equal(age['gain'+code],age[key]>=20)
        np.testing.assert_array_equal(age['loss'+code],age[key]<=-20)
        use = age[key].abs().ge(20)&loc.clear&age.cre_distance.le(250)
        pool = age.loc[use].sort_values(['cre_distance','center'],kind='stable').drop_duplicates('cre_order')
        panels = {}
        for sense,direction in [('G',pool[key].gt(0)),('L',pool[key].lt(0))]:
            for label,hit in [('both',pool.flag_both),('acloss',pool.flag_ac_loss),('neither',pool.flag_neither)]:
                s = pool[direction&hit]
                name = sense+'_'+label
                members = loc.loc[s.index,'index'].to_numpy()
                agree = ids[ids['mode'].eq('main')&ids.split.eq(code)&ids.name.eq(name)].ordered_ids
                np.testing.assert_array_equal(np.sort(members),agree.item())
                panels[name] = members
                c = data[members]/denom
                descriptors.append(dict(group=name,split=code,n=len(s),
                     distal=s.distal.sum(),ring_calls=s.ring_gain.sum(),
                     normal=s['total_normal'+code].mean(),adult=s['total_adult'+code].mean(),
                     interaction=s['total_interaction'+code].mean(),control=c[:,~BULK].mean(),
                     mutant=c[:,BULK].mean()))
        i,j = panels['L_both'],panels['G_acloss']
        logratio=np.log2(data[i].sum(0)/len(i))-np.log2(data[j].sum(0)/len(j))
        effects=stat(logratio)
        for name,side in [('L_both',i),('G_acloss',j)]:
            i0 = side
            x0 = data[i0]
            shares = x0/x0.sum(0)
            before,after = x0[:,~BULK].mean(1),x0[:,BULK].mean(1)
            for idx,k in enumerate(i0):
                diff = np.log2(1.-shares[idx])
                leave = logratio+diff if name=='L_both' else logratio-diff
                calculated.append(dict(split=code,group=name,cre=k,ref_order=x.order.iloc[k],chrom=x.chrom.iloc[k],
                    center=x.center.iloc[k],control_share=shares[idx,~BULK].mean(),
                    mutant_share=shares[idx,BULK].mean(),with_all=effects['effect'],
                    without=stat(leave,exact=False)['effect']))
    write(pd.DataFrame(descriptors),'source_panel_check.tsv')
    write(pd.DataFrame(calculated),'opposite_leverage.tsv.gz')


if __name__=='__main__':
    x = positions()
    independent_membership(x)
    check_all(x)
