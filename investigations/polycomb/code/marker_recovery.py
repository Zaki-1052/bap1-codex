# investigations/polycomb/code/marker_recovery.py
"""Check the complete autosomal consensus reconstruction using BEDTools independently of the subset search."""
import io
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

from helpers import AUTO,COLUMNS,CONS,DPA,TAB,bed,counts,hash_file,read,write
from marker_regions import intervals,MARKS,STRATA
from gene_sets_masks import MASKS
from peak_support import build,BIN

def merge_any(files):
    data=pd.concat([bed(f) for f in files],ignore_index=True).sort_values(COLUMNS)
    stdout=data.to_csv(sep='\t',index=False,header=False)
    proc=subprocess.run([str(BIN),'merge','-i','-'],input=stdout,text=True,capture_output=True,check=True)
    if proc.stderr:
        print('BEDTools diagnostics',proc.stderr[:500],flush=True)
    return read(io.StringIO(proc.stdout),header=None,names=COLUMNS)


def cleaned(values,masks,minimum):
    eligible=(values.end-values.start).ge(minimum).to_numpy()
    for panel in masks:
        eligible&=counts(values,panel)==0
    return values[eligible].sort_values(COLUMNS).reset_index(drop=True)


def run():
    files=read(TAB/'marker_region_sources.tsv')
    for v in files.itertuples(index=False):
        assert hash_file(Path(v.path))==v.sha
    sources=read(TAB/'h3k27me1_masks.tsv').set_index('key')
    masks=[]
    for label in ['cre_mask','gap']:
        path=MASKS[label]
        assert hash_file(path)==sources.at[label,'sha']
        masks.append(bed(path))
    d=read(TAB/'marker_regions_checked.tsv.gz')
    result=[];expected=[]
    rules=read(TAB/'marker_interval_sizes.tsv')
    print('candidate interval generation, verify every coordinate and both tails',flush=True)
    for name,stem in [*MARKS.items(),('ub4','K119ub')]:
        version='_v3' if name=='ub4' else ''
        sheet=DPA/f'samplesheets/{stem}samples_instance{version}.csv'
        roster=pd.read_csv(sheet,encoding='utf-8-sig')
        for gt in STRATA:
            sub=roster[roster.Condition.eq(gt)].sort_values('Replicate')
            selection=rules[(rules.mark==name)&(rules.condition==gt)].iloc[0]
            ids=list(map(int,selection.selected_reps.split(',')))
            source=sub[sub.Replicate.isin(ids)]
            assert source.Replicate.to_list()==ids
            paths=[Path(k) for k in source.Peaks]
            declared=bed(CONS/f'Epi/{stem}_{gt}{version}.bed')
            genotype=selection.threshold
            if genotype==2:
                raw=build(paths,2)
                cut=200
            else:
                assert name=='ub' and gt=='ctrl' and ids==[2,3] and genotype==1
                raw=merge_any(paths)
                cut=1
            observed=cleaned(raw,masks,cut)
            for definition in ['autosomes','all_contigs']:
                test=observed
                ref=declared
                if definition=='autosomes':
                    test=test[test.chrom.isin(AUTO)]
                    ref=ref[ref.chrom.isin(AUTO)]
                a=pd.MultiIndex.from_frame(test[COLUMNS])
                b=pd.MultiIndex.from_frame(ref[COLUMNS])
                assert a.is_unique and b.is_unique
                item=dict(mark=name,group=gt,chromosomes=definition,replicates=selection.selected_reps,
                          threshold=genotype,minimum_bp=cut,rebuilt=len(a),reported=len(b),
                          exact=a.isin(b).sum(),extra=(~a.isin(b)).sum(),missed=(~b.isin(a)).sum())
                result.append(item)
                if definition=='autosomes':
                    assert item['extra']==item['missed']==0,item
            # Match the same two-of-n and 200-bp rule across both genotypes.
            # This is a controlled sensitivity separate from the stored files.
            full_paths=[Path(f) for f in sub.Peaks]
            if full_paths!=paths or genotype!=2:
                raw=build(full_paths,2)
            equal=cleaned(raw,masks,200)
            equal=equal[equal.chrom.isin(AUTO)].reset_index(drop=True)
            prefix='same_'+name+'_'+gt
            intervals(d,equal,prefix)
            if name!='ub':
                np.testing.assert_array_equal(d[prefix+'_bp'],d[name+'_'+gt+'_bp'])
            expected.append(equal.assign(mark=name,group=gt))
            print(name,gt,'archived',len(declared),'reconstructed',len(observed),'harmonized autosomes',len(equal),flush=True)
    for gt in STRATA:
        fields=['same_'+k+'_'+gt for k in MARKS]
        observed=d[[k+'_any' for k in fields]].sum(axis=1)
        d['same_'+gt+'_none']=observed.eq(0)
        d['same_'+gt+'_all']=observed.eq(3)
        d['same_'+gt+'_all_below_10pct']=d[[k+'_fraction' for k in fields]].max(axis=1).lt(.1)
    audit=pd.DataFrame(result)
    write(audit,TAB/'marker_consensus_recovery.tsv')
    write(pd.concat(expected,ignore_index=True),TAB/'marker_same_threshold.bed.tsv.gz')
    write(d,TAB/'marker_recovered.tsv.gz')
    print(audit.to_string(index=False))


if __name__=='__main__':
    run()
