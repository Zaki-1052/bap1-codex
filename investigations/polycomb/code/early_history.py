# investigations/polycomb/code/early_history.py
"""How many nominal adult H3K27me3 acquisitions already appeared in the P12 group comparison?"""
from events import *
from peak_support import build

ANNOT={'ub':'K119ub','ac':'K27ac','me3':'K27me3'}
def peak_sets(d):
    files=[];counts=[]
    points=point(d); w=center_window(d,4001)
    for label,tag in ANNOT.items():
        sheet_path=DPA/f'samplesheets/P12_{tag}samples_instance.csv'
        sheet=pd.read_csv(sheet_path)
        files.append(sheet_path)
        shortsheet=None
        if label=='ac':
            # The instance sheet uses 3+3 samples and omits ctrl3 and mut2.
            # The historical four-pair list points to a former folder. Resolve by exact filename.
            assert sheet.SampleID.to_list()==['ctrl1','mut1','ctrl2','mut3','ctrl4','mut4']
            shortsheet=sheet
            earlier=DPA/'samplesheets/K27acsamples_P12_08052025.csv'
            files.append(earlier)
            sheet=pd.read_csv(earlier)
            sheet['Peaks']=[str(CONS.parent/'P12'/Path(f).name) for f in sheet.Peaks]
            assert set(shortsheet.Peaks)<set(sheet.Peaks)
        assert len(sheet)==8 and sheet.Replicate.to_list()==[1,1,2,2,3,3,4,4]
        for gt in ['ctrl','mut']:
            rows=sheet[sheet.Condition==gt].sort_values('Replicate')
            sources=[Path(p) for p in rows.Peaks]
            assert len(sources)==4 and all(x.is_file() for x in sources)
            original=CONS/'P12'/f'P12_{tag}_{gt}.bed'
            files.extend([original,*sources])
            ref=bed(original);test=build(sources,2)
            assert (ref.start<ref.end).all()
            first=pd.MultiIndex.from_frame(ref)
            second=pd.MultiIndex.from_frame(test)
            sites=[overlap_mask(points,bed(p)) for p in sources]
            key=f'P12_{label}_{gt}'
            d[key]=overlap_mask(points,ref)
            d[key+'_4kb']=overlap_mask(w,ref)
            d[key+'_rebuild']=overlap_mask(points,test)
            d[key+'_n']=np.sum(sites,axis=0)
            d[key+'_n1']=np.sum(sites[:2],axis=0)
            d[key+'_n2']=np.sum(sites[2:],axis=0)
            counts.append(dict(mark=label,condition=gt,all_original=len(first),all_rebuilt=len(second),
                               exact=first.isin(second).sum(),n=len(d),n_covered=d[key].sum(),
                               insufficient=(d[key]&d[key+'_n'].lt(2)).sum(),
                               disagree=(d[key]!=d[key+'_rebuild']).sum()))
            if shortsheet is not None:
                trio=[Path(v) for v in shortsheet.loc[shortsheet.Condition.eq(gt),'Peaks']]
                small=build(trio,2)
                z=overlap_mask(points,small)
                support=np.sum([overlap_mask(points,bed(p)) for p in trio],axis=0)
                d[key+'_three']=z
                counts.append(dict(mark=label+'_three',condition=gt,all_original=len(first),all_rebuilt=len(small),
                                exact=first.isin(pd.MultiIndex.from_frame(small)).sum(),n=len(d),n_covered=d[key].sum(),
                                insufficient=(d[key]&(support<2)).sum(),disagree=(d[key]!=z).sum()))
            if label in ['me3','ac'] and gt=='ctrl':assert d[key].equals(d['P12_'+label])
        for suffix in ['','_4kb','_rebuild']:
            d[f'P12_{label}_new'+suffix]=d[f'P12_{label}_mut'+suffix]&~d[f'P12_{label}_ctrl'+suffix]
            d[f'P12_{label}_lost'+suffix]=~d[f'P12_{label}_mut'+suffix]&d[f'P12_{label}_ctrl'+suffix]
    write(pd.DataFrame([dict(file=f,bytes=f.stat().st_size,sha256=hash_file(f)) for f in files]),TAB/'history_sources.tsv')
    print(pd.DataFrame(counts).to_string(index=False))
    write(pd.DataFrame(counts),TAB/'history_support.tsv')
    return d

def verify_reads(d):
    early=read(TAB/'raw_early_site_map30.tsv.gz').set_index('landmark').loc[d.landmark]
    assert early.new_site.to_numpy().tolist()==d.relative_new.to_list()
    tested=['gain','loss','large_gain','large_loss','positive_both','negative_both','all_up','all_down','ref_ctrl','ref_mut',
            'ref_enter','below','above','uncertain','logFC','FDR']
    d=d.join(early[tested].add_prefix('raw_'),on='landmark',validate='1:1')
    robust=read(TAB/'raw_early_robust_sites.tsv.gz').set_index('landmark').loc[d.landmark]
    d=d.join(robust[['always_gain','always_loss','always_pos','always_neg','always_positive_both','always_negative_both']],
             on='landmark',validate='1:1')
    ring=read(TAB/'ring_site_support.tsv.gz').set_index('landmark').loc[d.landmark]
    d['stringent_ring']=(ring.ring_gain&ring.map30_both_strict&ring.unique_both_strict).to_numpy()
    assert (d.stringent_ring&d.relative_new).sum()==17
    d['any_P12_support']=d.P12_me3_mut_n.gt(0)
    d['both_P12_support']=d.P12_me3_mut_n1.gt(0)&d.P12_me3_mut_n2.gt(0)
    d['P12_new_with_batch_support']=d.P12_me3_new&d.both_P12_support
    d['P12_ctrl_none']=d.P12_me3_ctrl_n.eq(0)
    d['P12_exclusive']=d.P12_new_with_batch_support&d.P12_ctrl_none
    d['P12_new_ub']=d.P12_me3_new&d.P12_ub_mut
    d['P12_new_ac_ctrl']=d.P12_me3_new&d.P12_ac_ctrl
    d['P12_new_ac_mut']=d.P12_me3_new&d.P12_ac_mut
    d['P12_new_raw']=d.P12_me3_new&d.raw_gain
    d['P12_raw_without_peak']=~d.P12_me3_ctrl&~d.P12_me3_mut&d.raw_gain
    return d

def summarize(d):
    scopes={'main':d,'held':d[d.held],'no_chr9':d[d.chrom!='chr9'],'P12_control_negative':d[~d.P12_me3_ctrl],
            'P12_control_peak':d[d.P12_me3_ctrl],'P12_ac':d[d.P12_ac_ctrl]}
    vars=[f'P12_{a}_{b}' for a in ANNOT for b in ['ctrl','mut','new','lost']]+[
          'P12_me3_ctrl_4kb','P12_me3_mut_4kb','P12_me3_new_4kb','P12_me3_new_rebuild','any_P12_support',
          'both_P12_support','P12_new_with_batch_support','P12_ctrl_none','P12_exclusive',
          'P12_new_ub','P12_new_ac_ctrl','P12_new_ac_mut','P12_new_raw','P12_raw_without_peak',
          'raw_gain','raw_loss','raw_large_gain','raw_positive_both','raw_negative_both','raw_all_up',
          'raw_ref_enter','raw_below','raw_above','always_gain','always_loss','always_pos','always_neg',
          'always_positive_both','always_negative_both','ring_gain','stringent_ring']
    contrasts=[];summary=[]
    for scope,data in scopes.items():
        mask=data.relative_new
        if not mask.any() or mask.all():continue
        for name in vars:
            r=compare(data,mask,data[name],name,scope)
            if r['events_case']==0 or r['events_other']==0:r['rr_lo']=r['rr_hi']=np.nan
            contrasts.append(r)
    group={'primary':np.ones(len(d),bool),'new':d.relative_new,'rest':~d.relative_new,
           'new_held':d.relative_new&d.held,'new_P12_both':d.relative_new&d.P12_me3_ctrl&d.P12_me3_mut,
           'new_P12_new':d.relative_new&d.P12_me3_new,'new_P12_neither':d.relative_new&~d.P12_me3_mut&~d.P12_me3_ctrl,
           'new_ring':d.relative_new&d.stringent_ring,'new_nonring':d.relative_new&~d.stringent_ring,
           'P12_new':d.P12_me3_new,'P12_other':~d.P12_me3_new}
    for key,flag in group.items():
        g=d[flag]
        x=dict(group=key,n=len(g),adult_new=g.relative_new.sum())
        for name in vars:x[name]=int(g[name].sum())
        for name in ['e_me3_c','e_me3_d','e_ac_c','e_ac_d','e_ub_d','me3_c','me3_d','ub_d','ac_d','raw_ref_ctrl','raw_ref_mut','raw_logFC','k36me2_d']:
            x[name+'_median']=g[name].median()
        summary.append(x)
    rr=pd.DataFrame(contrasts)
    q=pd.DataFrame(summary)
    print(q[['group','n','adult_new','P12_me3_ctrl','P12_me3_mut','P12_me3_new','P12_exclusive','P12_new_raw','raw_gain',
                'always_gain','P12_ac_ctrl','P12_ub_mut','raw_ref_ctrl_median','raw_ref_mut_median']].round(3).to_string(index=False))
    write(q,TAB/'history_overview.tsv')
    write(rr,TAB/'history_rates.tsv')
    cov=['landmark','chrom','center','held','relative_new','stringent_ring','e_me3_d','e_ub_d','e_ac_d','ub_d','ac_d','me3_d','k36me2_d']
    keep=list(dict.fromkeys(cov+[f for f in d if f.startswith(('P12_','raw_','always_'))]+vars))
    write(d[keep],TAB/'history_sites.tsv.gz')
    write(d.loc[d.relative_new,keep],TAB/'history_acquired.tsv')

if __name__=='__main__':
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout')
    assert d.relative_new.sum()==54
    measured=verify_reads(peak_sets(d))
    summarize(measured)
