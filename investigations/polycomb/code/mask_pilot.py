# investigations/polycomb/code/mask_pilot.py
"""Check the reference accounting on independent 5,000-pair records before full analysis."""
import numpy as np
import pandas as pd
import pysam

from mask_compare import CACHE, LABELS, PANEL, SPOT, verify_indices
from mask_quantify import KEY, TAB, Hidden, get_mask, read, selected, tally, write

def run():
    meta=read(PANEL).iloc[0]
    key=dict(run=meta.run_accession,label=meta.label,stage=meta.stage,condition=meta.condition,rep=meta.rep)
    header=read(TAB/'mask_h3k27_parser.tsv').set_index('reference')
    matrices=[]
    for group in LABELS:
        path=CACHE/'pilot'/(group+'.bin')
        a=np.fromfile(path,SPOT)
        assert len(a)==header.at[group,'pairs']
        matrices.append(pd.DataFrame(a).set_index('spot').add_prefix(group+'_'))
    assert matrices[0].index.equals(matrices[1].index)
    d=pd.concat(matrices,axis=1).reset_index()
    # The stored test subset comprises the first 5,000 trimmed spots in source stratum zero.
    from mask_samples import ranges
    assert ranges(meta)[0][1] <= d.spot.min() <= d.spot.max() <= ranges(meta)[0][2]
    d['stratum']=0
    intervals=get_mask()
    mapping={c:Hidden(x) for c,x in intervals.items()}
    counts,states,_,result=selected(d,mapping,key,expected_strata=1)
    print(states.to_string(index=False))
    print(result.to_string(index=False))
    regions=read(TAB/'mask_windows.tsv.gz')
    units=read(TAB/'mask_units.tsv.gz')
    i=pd.MultiIndex.from_frame(units[KEY]).get_indexer(pd.MultiIndex.from_frame(regions[KEY]))
    assert i.min()==0
    y,checks=tally(counts,regions,i,units)
    print('total window tests',checks,flush=True)
    labs=verify_indices()
    genome=[pysam.FastaFile(str(labs[k])+'.fa') for k in LABELS]
    for group in LABELS:
        assert len(counts[group])==header.at[group,'high']
        u=counts[group]
        exact=[]
        # Check whether each individual mate's reference alignment touches a differing base.
        for r in u[['ch','first','len1','second','len2','left','right']].itertuples(index=False):
            chrom=f'chr{r.ch}'
            x,z=[f.fetch(chrom,int(r.left),int(r.right)).upper() for f in genome]
            first=r.first-r.left
            second=r.second-r.left
            a=x[first:first+r.len1]!=z[first:first+r.len1]
            b=x[second:second+r.len2]!=z[second:second+r.len2]
            exact.append('both_mates' if a and b else 'one_mate' if a or b else 'gap_only' if x!=z else 'no_contact')
        match=pd.Series(exact).value_counts().sort_index()
        from_bins=result[result.reference.eq(group)].groupby('contact').n.sum().sort_index()
        np.testing.assert_array_equal(match.index,from_bins.index)
        np.testing.assert_array_equal(match.to_numpy(),from_bins.to_numpy())
        print(group,'both references directly checked',len(exact),flush=True)
    for f in genome:
        f.close()
    write(states,TAB/'mask_probe_states.tsv')
    write(result,TAB/'mask_probe_recovery.tsv')


if __name__=='__main__':
    run()
