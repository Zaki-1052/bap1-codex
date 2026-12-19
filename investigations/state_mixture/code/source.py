# investigations/state_mixture/code/source.py
"""Compare the original windows with and without a qualifying matched reference peak."""
from common import *
from panels import eligible, source_flags, read_panels
from effects import stat


def main():
    x = positions()
    w,r = tables()
    mapping = parquet(OUT/'source_mapping.parquet')
    p = read_panels()
    reports = []
    libraries = []
    for assay in ['end','mid']:
        recovered = bulk_counts(assay)
        for label,y in [('tiles',w),('ring',r)]:
            for table in [label,label+'_kb']:
                z = bulk_counts(assay,table)
                for mode in ['main','wide','partial']:
                    _,distal = eligible(x,mode)
                    scale = recovered[distal].mean(0)
                    for code in SPLITS:
                        q = mapping[(mapping['mode']==mode)&(mapping.source==label)&
                                    (mapping.split.astype(str)==code)]
                        matched = np.zeros(len(y),bool)
                        shared = np.zeros(len(y),bool)
                        matched[q.row[q.kept]] = True
                        shared[q.row[q.close]] = True
                        for name,mask in source_flags(y,label,code):
                            block = p[(p['mode']==mode)&p.name.eq(name)&(p.split==code)]
                            assert (mask&matched).sum()==block.number.item()
                            for sub,yes in [('all',mask),('matched',mask&matched),
                                     ('unmatched',mask&~matched),('no_near_cre',mask&~shared),
                                     ('near_excluded',mask&shared&~matched)]:
                                if not yes.any():continue
                                sums = z[yes].sum(0)
                                key = dict(table=table,assay=assay,mode=mode,split=code,name=name,
                                        subset=sub,n=int(yes.sum()),num_total=int(mask.sum()),
                                        fraction=round(float(yes.sum()/mask.sum()),6),
                                        control_count_share=sums[~BULK].sum()/z[mask][:,~BULK].sum())
                                libraries.append({**key,**dict(zip(NAMES,sums.astype(int)))})
                                ok = (sums>0).all()
                                fit = stat(np.log2(sums/yes.sum()/scale)) if ok else {}
                                reports.append({**key,'all_nonzero':ok,**fit})
    tab = pd.DataFrame(reports)
    write(tab,'source_effects.tsv.gz')
    write(pd.DataFrame(libraries),'source_libraries.tsv.gz')
    keep = tab.query("mode=='main' and split=='11' and assay=='end' and table in ['tiles','ring'] and "
                     "name in ['R_gain','R_below','G_all','L_all','G_both','G_neither','L_acloss','L_rest']")
    print(keep[['name','subset','n','control_count_share','effect','lo','hi']].round(3).to_string(index=False))
    print('zero count library',(~tab.all_nonzero).sum())


if __name__=='__main__':
    main()
