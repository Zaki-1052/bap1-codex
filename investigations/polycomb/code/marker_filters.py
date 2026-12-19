# investigations/polycomb/code/marker_filters.py
"""Classify the exact extra intervals and construct a same-rule sensitivity for all three assays."""
from pathlib import Path

import numpy as np
import pandas as pd
from helpers import AUTO,COLUMNS,CONS,DPA,TAB,bed,counts,hash_file,read,write
from marker_consensus import summary,candidate,frame,codes
from marker_regions import intervals,MARKS,STRATA
from gene_sets_masks import MASKS


def check(tag,gt,reference,proposed,minimum):
    old=reference[reference.chrom.isin(AUTO)].sort_values(COLUMNS)
    is_prior=pd.MultiIndex.from_frame(proposed[COLUMNS]).isin(pd.MultiIndex.from_frame(old[COLUMNS]))
    assert np.sum(is_prior)==len(old) and not proposed.duplicated(COLUMNS).any()
    d=proposed.assign(archive=is_prior,mark=tag,condition=gt,width=proposed.end-proposed.start)
    counts_by_mask={}
    for label,b in MASKS.items():
        bad=bed(b)
        d[label]=counts(proposed,bad)>0
        counts_by_mask[label]=d[label].to_numpy()
    d['eligible']=d.width.ge(minimum)
    counts_by_mask['any']=np.column_stack(list(counts_by_mask.values())).any(axis=1)
    rows=[]
    for k,values in counts_by_mask.items():
        drop=d.eligible&values
        rows.append(dict(mark=tag,condition=gt,rule=k,minimum=minimum,n0=len(d),n=d.eligible.sum(),reported=len(old),
                         reported_in_mask=(drop&d.archive).sum(),added_in_mask=(drop&~d.archive).sum(),
                         added_anywhere=(d.eligible&~d.archive).sum(),missed=(d.archive&~d.eligible).sum(),
                         unreported_retained=(d.eligible&~d.archive&~values).sum()))
    return d,pd.DataFrame(rows)


def main():
    d=read(TAB/'marker_regions_checked.tsv.gz')
    prior=read(TAB/'marker_reconstruction_best.tsv')
    source=read(TAB/'marker_region_sources.tsv')
    for f in source.itertuples(index=False):
        assert hash_file(Path(f.path))==f.sha
    masks=[];extras=[];info=[]
    for tag,mark in [*MARKS.items(),('ub4','K119ub')]:
        suffix='_v3' if tag=='ub4' else ''
        path=DPA/f'samplesheets/{mark}samples_instance{suffix}.csv'
        sheet=pd.read_csv(path,encoding='utf-8-sig')
        for gt in STRATA:
            rows=sheet[sheet.Condition.eq(gt)].sort_values('Replicate')
            paths=[Path(p) for p in rows.Peaks]
            ref=bed(CONS/f'Epi/{mark}_{gt}{suffix}.bed')
            best=prior[(prior.mark==tag)&(prior.condition==gt)].iloc[0]
            assert best.missed==0
            selected=[int(i)-1 for i in best.selection.split(',')]
            use=sum(1<<i for i in selected)
            grid=summary(paths)
            first,last=candidate(grid,use,int(best.threshold),1)
            y=frame(first,last)
            rule=1 if best.threshold==1 else 150
            results,diagnostic=check(tag,gt,ref,y,rule)
            masks.append(diagnostic)
            extra=results[~results.archive].copy()
            extras.append(extra)
            obs=results[results.archive]
            info.append(dict(mark=tag,condition=gt,selected_reps=','.join(str(rows.Replicate.iloc[i]) for i in selected),
                    threshold=best.threshold,archived=len(obs),rebuilt=len(y),outside=len(extra),
                    archived_min=obs.width.min(),archived_max=obs.width.max(),extra_min=extra.width.min(),
                    extra_median=extra.width.median(),extra_max=extra.width.max(),
                    middle_extra=extra.width.between(obs.width.min(),obs.width.max()).sum()))
            # For the working sensitivity use the *entire* corresponding sample sheet,
            # the same >=2 support rule and the 150 bp threshold in both genotypes.
            a,b=candidate(grid,(1<<len(paths))-1,2,150)
            direct=frame(a,b)
            prefix='same_'+tag+'_'+gt
            intervals(d,direct,prefix)
            if tag=='ub':
                np.testing.assert_array_equal(d[prefix+'_bp'],d['ub6_'+gt+'_bp'])
        print('compared',tag,flush=True)
    for gt in STRATA:
        fields=['same_'+k+'_'+gt for k in MARKS]
        observed=d[[k+'_any' for k in fields]].sum(axis=1)
        d['same_'+gt+'_none']=observed.eq(0)
        d['same_'+gt+'_all']=observed.eq(3)
        d['same_'+gt+'_all_below_10pct']=d[[k+'_fraction' for k in fields]].max(axis=1).lt(.1)
    table=pd.concat(masks,ignore_index=True)
    added=pd.concat(extras,ignore_index=True)
    sizes=pd.DataFrame(info)
    print(sizes.to_string(index=False))
    print(table[table.rule.eq('any')].to_string(index=False))
    write(sizes,TAB/'marker_interval_sizes.tsv')
    write(table,TAB/'marker_interval_masks.tsv')
    write(added,TAB/'marker_extra_intervals.tsv.gz')
    write(d,TAB/'marker_harmonized.tsv.gz')


if __name__=='__main__':
    main()
