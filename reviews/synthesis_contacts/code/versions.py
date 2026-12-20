# reviews/synthesis_contacts/code/versions.py
"""Check the revised laboratory inputs against earlier audits. Never run lab scripts."""
import argparse
import collections
import gzip
import hashlib
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import scipy
from scipy.special import bdtrc

OUT = Path(__file__).resolve().parents[1]
RR = OUT.parents[1]
LAB = Path(os.environ.get('LAB_2', '/data2/rs_256'))
PAPER = LAB/'hic/cool/paper'
DM = LAB/'hic/cool/exploratory/polycomb_loops_development/fithic_trans_dm'
RUN = LAB/'workdir/overlap/runs/261219_HM_in_cmpt_tested'
CACHE = OUT/'data/lab'
INPUTS = {}
COLUMNS = ['chrom','start','end']
CHROMS = ['chr'+str(i) for i in range(1,20)]
F1 = PAPER/'Figure1_domain_remodeling'
F2 = PAPER/'Figure2_active_cis_loops'
F3 = PAPER/'Figure3_polycomb_cis_range'
F6 = PAPER/'Figure6_strong_cPcG'
F7 = PAPER/'Figure7_ring1b'
S1 = PAPER/'Supplementary/S1_data_quality_compartments'
SAVING = False


def source(file, name=None):
    """Collect a small frozen copy of only the relevant lab files, with source IDs."""
    file = Path(file)
    if name:
        cache = CACHE/name
        if SAVING:
            raw = file.read_bytes()
            if name.endswith('.gz') and file.suffix != '.gz':
                raw = gzip.compress(raw,mtime=0)
            if cache.exists() and raw != cache.read_bytes():
                raise ValueError(f'Different source already archived under {cache}')
            cache.write_bytes(raw)
        else:
            return cache
    cfg = file.stat()
    with file.open('rb') as h:
        digest = hashlib.file_digest(h,'sha256').hexdigest()
    assert file.stat().st_mtime_ns == cfg.st_mtime_ns
    INPUTS[file] = dict(path=str(file), size=cfg.st_size, sha256=digest,
                        mtime_utc=datetime.fromtimestamp(cfg.st_mtime,timezone.utc).isoformat(),
                        copy=name)
    return cache if name else file


def collect_full(name):
    if name.endswith('.gz'):
        return pd.read_csv(CACHE/name, sep='\t', header=None, usecols=[0,1,2], names=COLUMNS)
    raise ValueError(name)


def staged_bed(file, name):
    p = source(file,name+'.bed.gz')
    return pd.read_csv(p, sep='\t',header=None,usecols=[0,1,2],names=COLUMNS)


def multiset(x, cols=COLUMNS):
    return collections.Counter(x[cols].itertuples(index=False,name=None))


def intersect(x,y):
    """Return interval hits in half-open BED coordinates. Multiple hits count only once."""
    v = np.zeros(len(x),bool)
    for c,idx in x.groupby('chrom').indices.items():
        a=x.iloc[idx]; b=y[y.chrom==c]
        v[idx] = (np.searchsorted(np.sort(b.start),a.end,side='left') >
                  np.searchsorted(np.sort(b.end),a.start,side='right'))
    return v


def log2or(n,a,N,A):
    return np.log2((a+.5)*(N-A-n+a+.5)/((n-a+.5)*(A-a+.5)))


def shapes():
    """Read true full-peak vs annotation fields from the same 7 archived workbooks."""
    for f,fn in [(F1/'scripts/panelC_overlap/stage_beds.py','F1_stage.source.py.txt'),
                 (F1/'scripts/panelC_overlap/run_261219.R','F1_test.source.R.txt'),
                 (F1/'scripts/panelC_overlap/label_shuffle.R','F1_shuffle.source.R.txt')]:
        source(f,fn)
    panels = {'adult':pd.read_csv(source(F1/'results/F1C_overlap_enrichment.csv','F1C.csv')),
              'P12':pd.read_csv(source(S1/'results/S1_overlap_cmpt_P13.csv','S1F.csv'))}
    lab_rows = {'adult':pd.read_csv(source(F1/'results/panelC_overlap/HM_in_TAD_cmpt_fullpeak_combined_results.csv',
                                            'adult_label_tests.csv')),
                'P12':pd.read_csv(source(RUN/'P13_HM_in_cmpt_fullpeak/P13_HM_in_cmpt_fullpeak_combined_results.csv',
                                         'P12_label_tests.csv'))}
    mask = staged_bed(LAB/'workdir/Func_annotation_v2/mm10_permutation_mask.bed','perm_mask')
    source_info = pd.read_table(RR/'paper/fullpeaks/sources.tsv').dropna(subset=['stage'])
    earlier = pd.read_table(RR/'paper/fullpeaks/effects.tsv')
    full_table = pd.read_parquet(RR/'paper/fullpeaks/inputs.parquet')
    widths=[]; cells=[]
    for info in source_info.itertuples():
        stage=info.stage; mark=info.assay
        folder=RUN/('beds_adult' if stage=='adult' else 'beds_P13')
        sname=stage+'_'+mark
        mini=CACHE/(sname+'_fields.tsv.gz')
        if SAVING:
            f=source(PAPER/'reference/diffbind/fullpeak_diffbind'/Path(info.path).name)
            assert INPUTS[f]['sha256']==info.sha256
            book=openpyxl.load_workbook(f,read_only=True,data_only=True)
            sheet=book['Output']; sheet.reset_dimensions()
            it=sheet.iter_rows(values_only=True,max_col=14)
            x=pd.DataFrame(it,columns=list(next(it)))
            book.close()
            x=x[x.Peak_Chr.isin(CHROMS)].copy()
            assert x.seqnames.eq(x.Peak_Chr).all()
            assert x.FDR.notna().all() and x.Fold.notna().all()
            x['label']=np.where(x.FDR<.05,np.sign(x.Fold),0).astype(int)
            x[['seqnames','start','end','Peak_Start','Peak_End','label']].to_csv(
                mini,sep='\t',index=False,compression={'method':'gzip','mtime':0})
        x=pd.read_table(mini).rename(columns={'seqnames':'chrom'})
        x['start']-=1; x['Peak_Start']-=1
        f=x[['chrom','Peak_Start','Peak_End','label']].set_axis(COLUMNS+['label'],axis=1)
        a=x[COLUMNS+['label']].copy()
        assert len(f)==len(a)==int(info.selected_rows)
        v=full_table[(full_table.stage==stage)&(full_table.assay==mark)]
        assert multiset(f,COLUMNS+['label'])==multiset(v,COLUMNS+['label'])
        print(sname,'full regions',len(v),flush=True)
        for label,sign in [('tested',None),('up',1),('down',-1)]:
            src=staged_bed(folder/(mark+'_'+label+'.bed'),sname+'_'+label)
            sub=np.ones(len(x),bool) if sign is None else x.label==sign
            assert multiset(src)==multiset(a.loc[sub])
            full=f.loc[sub]; gap=full.end-full.start
            wid=src.end-src.start
            widths.append(dict(stage=stage,assay=mark,set=label,n=len(src),staged_matches_annotation=len(src),
                               staged_matching_full=sum((multiset(src)&multiset(full)).values()),
                               staged_401bp=(wid==401).sum(),staged_median=wid.median(),
                               full_median=gap.median(),full_gt_10kb=(gap>10000).sum()))
        for geometry,z in [('staged',a),('full',f)]:
            z=z[~intersect(z,mask)]
            for row in lab_rows[stage].itertuples():
                if not row.QuerySet.startswith(mark+'_'):
                    continue
                target=row.TargetSet
                if target.startswith('TAD') and target=='TAD_invariant': continue
                if stage=='adult':
                    ref=panels[stage].query('query==@row.QuerySet and target==@target')
                else:
                    query={'K119ub':'H2Aub','K27ac':'H3K27ac','K27me3':'H3K27me3'}[mark]+' '+row.QuerySet.split('_')[1]
                    region={'A_cmpt_P13':'A compartment','B_cmpt_P13':'B compartment','PC1_up_P13':'PC1 up','PC1_down_P13':'PC1 down'}[target]
                    ref=panels[stage].query('query==@query and region==@region')
                assert len(ref)==1,(target,stage,mark,ref)
                assert ref.observed.item()==row.observed and ref.log2OR.item()==row.log2OR
                b=staged_bed(folder/(target+'.bed'),'target_'+target)
                label=1 if row.QuerySet.endswith('up') else -1
                hit=intersect(z,b); sub=z.label.to_numpy()==label
                n=int(sub.sum()); obs=int(hit[sub].sum()); N=len(z); A=int(hit.sum())
                score=log2or(n,obs,N,A)
                if geometry=='staged':
                    assert (n,obs,N,A)==(row.n_query,row.observed,row.n_universe,row.n_target_in_universe)
                    assert np.isclose(score,row.log2OR,rtol=0,atol=.000051)
                prev=earlier[(earlier.stage==stage)&(earlier['query']==row.QuerySet)&(earlier.target==target)]
                assert len(prev)==1
                if geometry=='full':
                    assert (n,obs,N-n,A-obs)==tuple(prev.iloc[0][['n','hits','others','other_hits']])
                cells.append(dict(stage=stage,query=row.QuerySet,target=target,geometry=geometry,n=n,hits=obs,
                                  other_n=N-n,other_hits=A-obs,log2OR=score,
                                  live_log2OR=row.log2OR,change_vs_live=score-row.log2OR,
                                  sign_diff=np.sign(score)!=np.sign(row.log2OR)))
    w=pd.DataFrame(widths)
    c=pd.DataFrame(cells)
    assert len(c)==144 and len(w)==21
    w.to_csv(OUT/'checks/lab_widths.tsv',sep='\t',index=False)
    c.to_csv(OUT/'checks/geometry.tsv',sep='\t',index=False)
    print(w.query('set=="tested"').to_string(index=False))
    v=c[c.geometry=='full'].copy()
    print('sign changes',v.sign_diff.sum())
    print('Largest differences\n',v.loc[v.change_vs_live.abs().nlargest(8).index].to_string(index=False))


def loop_version():
    """Did current 2A consume the finest-resolution coordinates?"""
    for f,n in [(F2/'scripts/edger3x3/03_select_finest.py','F2_selection.source.py.txt'),
                (F2/'scripts/panelE_overlap/run_261220_spatial.R','F2_spatial.source.R.txt'),
                (F2/'scripts/panelE_overlap/stage_beds.py','F2_stage.source.py.txt'),
                (F3/'results/F3F_longcis_saddle_decomp.csv','F3F.csv'),
                (F3/'results/F3G_shortcis_saddle_decomp.csv','F3G.csv'),
                (F3/'results/F3C_shared_anchor_pairs.csv','F3C.csv'),
                (F6/'results/F6C_focal_breadth.csv','F6C.csv')]:
        source(f,n)
    a=pd.read_csv(source(F2/'results/F2A_loop_volcano.csv','F2A.csv.gz'))
    finest=pd.read_table(source(PAPER/'reference/loops/finest_nonredundant_adult.bedpe','F2_finest.tsv.gz'))
    k=['chr1','start1','end1','chr2','start2','end2']
    assert not a.duplicated(k).any() and not finest.duplicated(k).any()
    assert (multiset(a,k)-multiset(finest,k))=={}
    cands=pd.read_table(RR/'reviews/audit_contacts/loops/adult_candidates.tsv.gz')
    independently_picked=cands.sort_values(['resolution','start1','start2']).drop_duplicates('cluster')
    assert multiset(independently_picked,k)==multiset(finest,k)
    prev=pd.read_table(RR/'reviews/audit_contacts/loops/adult_refits.tsv.gz').query('rule=="finest"')
    overlap=a.merge(prev,on=k,how='outer',indicator=True,suffixes=['','_previous'])
    print('2A tested, previous finest comparison',pd.crosstab(overlap._merge,overlap.direction,dropna=False))
    print('2A exact sizes',len(a),len(prev),len(finest),overlap._merge.value_counts())
    assert np.array_equal(a.direction,np.where(a.FDR<.05,np.where(a.logFC>0,'up_in_mutant','down_in_mutant'),'non_significant'))
    print('2A status',a.direction.value_counts().to_dict())
    f=pd.read_csv(source(F2/'results/F2F_loop_fate_by_class.csv','F2F.csv'))
    p=f[f.loop_class.str.startswith('Polycomb')].iloc[0]
    labs=pd.read_table(source(PAPER/'reference/loops/edger_3x3_loops_adult_annotated.tsv','F2_classified.tsv.gz'))
    assert multiset(a,k+['direction'])==multiset(labs,k+['direction'])
    both=labs.query('anchor1_type=="Polycomb" and anchor2_type=="Polycomb"')
    assert p.n==len(both) and np.isclose(p.pct_gained,100*(both.direction=='up_in_mutant').mean())
    print('2F Polycomb',len(both),both.direction.value_counts().to_dict())
    print('2F other',len(labs)-len(both),labs.direction.value_counts().sub(both.direction.value_counts()).to_dict())
    e=pd.read_csv(source(F2/'results/F2E_overlap_enrichment.csv','F2E.csv'))
    spatial=pd.read_csv(source(F2/'results/panelE_overlap/HM_in_loops_spatial_combined.csv','F2E_spatial.csv'))
    joint=e.merge(spatial,left_on=['query','target'],right_on=['QuerySet','TargetSet'])
    assert len(joint)==24 and np.array_equal(joint.observed_x,joint.observed_y)
    assert np.allclose(np.log2(joint.observed_x/joint.null_mean),joint.log2OE,atol=.000051)
    print('2E spatial',len(joint),'OR/OE sign disagreements',int((np.sign(joint.log2OE)!=np.sign(joint.log2OR_x)).sum()))
    c=pd.read_csv(CACHE/'F3C.csv')
    assert np.array_equal(c.gained_span<c.lost_span,c.shorter)
    print('3C shared anchors',len(c),int(c.shorter.sum()),c.gained_span.median(),c.lost_span.median())


def fithic():
    for f,n in [(F7/'scripts/fithic_trans_100kb.py','F7_refit.source.py.txt'),
                (F7/'scripts/build_trans_anchors_v2.py','F7_anchors.source.py.txt'),
                (F7/'scripts/ring1b_circos.py','F7_circos.source.py.txt'),
                (F7/'scripts/ring1b_samplesheet.csv','F7_samples.csv')]:
        source(f,n)
    manifest=pd.read_csv(source(F7/'results/trans_v2/MANIFEST.csv','F7_manifest.csv')).set_index('tp')
    key=['chr1','fragmentMid1','chr2','fragmentMid2']
    calls={}; rows=[]
    for age in ['adult','P13']:
        for group in ['ctrl','mut']:
            root=DM/age
            tag=age+'_'+group
            run=json.loads(source(root/(group+'_100_run.json'),tag+'_run.json').read_text())
            log=source(root/(group+'_100_out/FitHiC.fithic.log'),tag+'_FitHiC.log').read_text()
            kept,discarded=map(int,re.search(r'Out of (\d+) loci (\d+) were discarded',log).groups())
            n,counts=map(int,re.search(r'Observed, Inter-chr all: pairs= (\d+)\s+totalCount= (\d+)',log).groups())
            assert kept==run['bins_kept'] and n==run['inter_pairs'] and discarded==0
            q=pd.read_csv(source(F7/f'results/trans_v2/{age}/{group}_100_sig_anchor_trans.csv',tag+'_hits.csv.gz'))
            bias=pd.read_table(source(root/(group+'_100_bias.gz'),tag+'_bias.tsv.gz'),header=None,names=['chrom','mid','b'])
            assert len(bias)==kept and bias.b.between(.5,2).all()
            b=bias.set_index(['chrom','mid']).b
            for j in [1,2]:
                idx=pd.MultiIndex.from_frame(q[['chr'+str(j),'fragmentMid'+str(j)]])
                assert np.allclose(b.reindex(idx),q['bias'+str(j)],rtol=1.e-6)
            assert len(q)==manifest.loc[age,group] and (q['q-value']<.001).all() and (q.chr1!=q.chr2).all()
            pr=q.bias1.to_numpy()*q.bias2.to_numpy()/n
            p=bdtrc(q.contactCount.to_numpy(dtype=int)-1,counts,pr)
            ref_p=q['p-value'].to_numpy()
            assert np.array_equal(p==0,ref_p==0)
            valid=ref_p>0
            err=np.max(abs(p[valid]/ref_p[valid]-1))
            assert np.isfinite(err) and err<1.e-5
            assert np.allclose(pr*counts,q.ExpCC,rtol=1.e-6)
            rows.append(dict(age=age,group=group,trans_before=run['trans_'+group],thin_frac=run['thin_frac'],
                             trans_after_mask=counts,pixels=n,bins=kept,discarded=discarded,
                             median_bias=bias.b.median(),n_hits=len(q),both_underflow=int((~valid).sum()),max_p_relative_error=err))
            calls[age,group]=set(multiset(q,key))
        u=pd.read_csv(source(F7/f'results/trans_v2/{age}/union_100_sig_anchor_trans.csv',age+'_F7_union.csv.gz'))
        assert calls[age,'ctrl']|calls[age,'mut']==set(multiset(u,key)) and len(u)==manifest.loc[age,'union']
    v=pd.DataFrame(rows)
    v.to_csv(OUT/'checks/F7_bias.tsv',sep='\t',index=False)
    print(v.to_string(index=False))
    h=pd.read_csv(source(F7/'results/ring1b_circos_edges.csv','F7H.csv.gz'))
    assert (multiset(h,key)-collections.Counter(calls['adult','mut']|calls['adult','ctrl']))=={}
    ratio=np.log2(h.oe_ko.clip(lower=.001)/h.oe_wt.clip(lower=.001))
    assert np.allclose(ratio.clip(-2,2),h.log2)
    exposure=np.array([(k in calls['adult','ctrl'],k in calls['adult','mut']) for k in h[key].itertuples(index=False,name=None)])
    labels=np.select([exposure.all(axis=1),exposure[:,0],exposure[:,1]],['both','control_only','mutant_only'],default='absent')
    assert (labels!='absent').all()
    rows=[]
    for lab,m in [('all',np.ones(len(h),bool))]+[(z,labels==z) for z in np.unique(labels)]:
        rows.append(dict(selection=lab,n=m.sum(),weaker=(ratio[m]<0).sum(),stronger=(ratio[m]>0).sum(),
                         fraction_weaker=(ratio[m]<0).mean(),median=ratio[m].median(),
                         log2_ratio_sums=np.log2(h.oe_ko[m].sum()/h.oe_wt[m].sum())))
    z=pd.DataFrame(rows)
    print(z.to_string(index=False))
    z.to_csv(OUT/'checks/F7H.tsv',sep='\t',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--snapshot',action='store_true',help='Check live records and cache a compact local copy. Never overwrite.')
    args=p.parse_args(); SAVING=args.snapshot
    CACHE.mkdir(parents=True,exist_ok=True)
    print('Versions',pd.__version__,np.__version__,scipy.__version__,openpyxl.__version__)
    fithic()
    loop_version()
    shapes()
    if SAVING:
        pd.DataFrame(INPUTS.values()).to_csv(OUT/'checks/lab_sources.tsv',sep='\t',index=False)
    print('All checks passed.')
