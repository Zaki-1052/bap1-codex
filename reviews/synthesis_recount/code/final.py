# reviews/synthesis_recount/code/final.py
"""Check study versions, assay overlap summaries, successful refits and representative effects."""
from paths import *
def inputs():
    local=list(sorted((INV/'discordance/code').glob('*.py')))
    for key in ['panel.parquet','regions.parquet','support.parquet','weights.parquet','balance_w.parquet',
                'balance_checks.parquet','balance_terms.parquet','marks.tsv','marks_qc.tsv','rotations.tsv',
                'splits.tsv','first_screen_counts.tsv','effects.tsv.gz']:
        local.append(D/key)
    for key in ['core','mid','outer','full','region']:
        local.append(D/f'dna_{key}.parquet')
        if key!='region':local.append(D/f'chromatin_{key}.parquet')
    for p in ['acquisition/results/windows.parquet','acquisition/results/libraries.tsv',
            'regulatory_dna/results/calibration_gain_quadratic.tsv','masking/results/rematch_ub_6_windows.parquet',
            'masking/results/paired_ub_6_genome.parquet','temporal_order/results/libraries.tsv',
            'temporal_order/results/peak_counts.tsv.gz']:
        local.append(INV/p)
    local.extend([V/'assignments.tsv',INV.parent/'reviews/opus_audit/offset_marks/results/p99_own.tsv',
                  INV.parent/'manifests/evoc_samples.tsv',INV.parent/'results/core/genes.tsv.gz',INV.parent/'results/core/islands.tsv.gz'])
    external=[P/'mariner_hi-c/abc/reference/mm10_merged_blacklist.bed',P/'mariner_hi-c/tads/cre_artifact_blacklist.bed',
        Path('/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed')]
    for name in ['ATAC','K27ac']:
        external.append(Path('/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi')/f'{name}_ctrl.bed')
    d=pd.DataFrame([dict(path=str(f.relative_to(INV.parent)) if f in local else str(f),bytes=f.stat().st_size,sha256=digest(f)) for f in local+external])
    write(d,'input_hashes.tsv')

def main():
    versions()
    inputs()
    v=allocations()
    print('Repeated centers',v.groupby('row').group.nunique().value_counts().to_dict())
    print('Group support',v.groupby('group').agg({'row':['size','nunique']}))
    q=read(Y/'recount.tsv')
    rows=read(Y/'refit_differences.tsv').query("variant=='original'")
    report=[]
    for target in rows.itertuples():
        for stage in ['adult','P12','CAC']:
            k=stage+'_T' if stage!='CAC' else stage
            for zone in ['core','mid','outer']:
                hit=q.query("design=='main' and outcome==@k and zone==@zone and comparison==@target.contrast")
                val=getattr(target,zone+'_'+stage)
                report.append(dict(contrast=target.contrast,stage=stage,zone=zone,refitted=val,observed=hit.effect.item(),gap=val-hit.effect.item()))
    t=pd.DataFrame(report)
    write(t,'refit_vs_recount.tsv')
    print('Independent fit - exported weight estimate max absolute gap',abs(t.gap).max())
    assert abs(t.gap).max()<.0001
    a=read(Y/'refits.tsv.gz')
    print('Per assignment minimum ess, maximum single weight by refit',a.groupby('variant').agg({'ess':'min','largest':'max'}).round(4).to_string())
    print('T12 and adult raw_U checks, including windows lacking either calibrated support')
    sig=read(Y/'counts.tsv').query("arm=='pre' and group=='KR'")
    print(sig[['screen','n','cross','reverse','joint','joint_reverse','both','both_reverse']].to_string(index=False))
    hs=read(Y/'holdout_by_rotation.tsv')
    print('Largest residual across rotations')
    print(hs.query("contrast in ('U_vs_neither','both_vs_A')").groupby('contrast')[['mid_ac','mid_ub','core_adult','mid_adult','outer_adult']].agg(['min','max']).round(4).to_string())
    x=read(Y/'residual_fits.tsv')
    print(x.groupby(['contrast','step']).agg({'min_ess':'min','largest':'max','max_gap':'max'}).round(5).to_string())
    assert np.all(x.max_gap<.01)
    print('Complete')
if __name__=='__main__':main()
