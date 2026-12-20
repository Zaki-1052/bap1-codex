# reviews/synthesis_recount/code/counts.py
"""Recover the joint signs without conditioning on both calibrations."""
import itertools
from paths import *
ZONES=['core','mid','outer']
MOLECULES=['T','M','H']
ARM=['KR','Ac']
SUPPORT=['CG','CAC','CC','CTC','other_CA']

def joint(x):
    # Unweighted, per-window pairs for the selected first-screen population.
    p=x[['core_0','core_1']].mean(axis=1)
    q=x[['outer_0','outer_1']].mean(axis=1)
    ca=x['core_CAC']
    cb=x['mid_CAC']
    co=(p<0)&(q>0)
    rev=(p>0)&(q<0)
    confirmed=(x[['core_0','core_1']].max(axis=1)<0)&(x[['outer_0','outer_1']].min(axis=1)>0)
    opposite=(x[['core_0','core_1']].min(axis=1)>0)&(x[['outer_0','outer_1']].max(axis=1)<0)
    cac_positive=(ca<0)&(cb>0)
    cac_negative=(ca>0)&(cb<0)
    overlap=x.assign(b=x.center//25000).groupby(['chrom','b']).ngroups
    return dict(n=len(x),cross=co.sum(),reverse=rev.sum(),strict_cross=((p< -5)&(q>1)).sum(),
                strict_reverse=((p>5)&(q< -1)).sum(),both=confirmed.sum(),both_reverse=opposite.sum(),
                CAC_cross=cac_positive.sum(),CAC_reverse=cac_negative.sum(),joint=(co&cac_positive).sum(),
                joint_reverse=(rev&cac_negative).sum(),distinct_25kb=overlap,core=p.mean(),
                outer=q.mean(),CAC_core=ca.mean(),CAC_mid=cb.mean())

def eligible():
    win=pd.read_parquet(INV/'acquisition/results/windows.parquet')
    raw=pd.read_parquet(INV/'masking/results/paired_ub_6_genome.parquet')
    assert (win[['chrom','start']].to_numpy()==raw[['chrom','start']].to_numpy()).all()
    high=(np.log2((raw.lab_mut+.25)/(raw.lab_ctrl+.25))>.5)&(raw.lab_coverage>=18)
    kr=(win.k4_pool>=10)&(win.ring_pool>=10)&(win.k4_d>.5)&(win.ring_d>.5)
    ac=(win.ac_pool>=10)&(win.ac_d<-.5)
    assert kr.equals(win.flag_both) and ac.equals(win.flag_ac_loss)
    windows=pd.read_parquet(D/'regions.parquet',filters=[('panel','=','window')]).set_index('ref')
    assert win.index.equals(windows.index)
    assert (windows[['chrom','start']].to_numpy()==win[['chrom','start']].to_numpy()).all()
    pre=windows.loc[windows.clean & high & (kr^ac)].copy()
    pre['group']=np.where(kr.loc[pre.index],'KR','Ac')
    for k,l in itertools.product([1,2],repeat=2):
        pre[f'gain{k}{l}']=win.loc[pre.index,f'gain{k}{l}']
    # Load the original 500 bp measurements with neither an early screen nor matching applied here.
    fields=['row']+['n'+k for k in SUPPORT]+[f'T{k}' for k in range(16)]+['CAC_ctrl','CAC_mut']
    for z in [*ZONES,'full','region']:
        f=W/f'retained/discordance/profile/{z}.parquet'
        q=pd.read_parquet(f,columns=fields,use_threads=False).set_index('row').loc[pre.row].copy()
        q.index=pre.index
        pre=pre.loc[(q[['n'+k for k in SUPPORT]]>0).all(axis=1)].copy()
        if z in ZONES:
            pre[z+'_CAC']=(q.CAC_mut-q.CAC_ctrl).astype(float)
            for i in [*range(4),*range(8,12)]:
                pre[f'{z}_T{i}']=q[f'T{i}']
                pre[f'{z}_d{i}']=q[f'T{i+4}'].astype(float)-q[f'T{i}'].astype(float)
    return pre

def disjoint(x):
    order=x.sort_values(['chrom','center'])
    last={}
    out=[]
    for site in order.itertuples():
        if site.center>=last.get(site.chrom,0)+25000:
            out.append(site.Index)
            last[site.chrom]=site.center
    assert (order.loc[out].groupby('chrom').center.diff().dropna()>=25000).all()
    return order.loc[out]

def main():
    versions()
    all_windows=eligible()
    weights=windows()
    old=read(D/'first_screen_counts.tsv').query("comparison=='raw_U'").set_index('group')
    output=[]
    extras=[]
    for e,l in itertools.product([1,2],repeat=2):
        screen=f'w{e}{l}'
        use=all_windows.loc[all_windows[f'gain{e}{l}']].copy()
        # Test controls are from the opposite adult batch.
        test=10-l
        ctrl=(use[f'core_T{7+l}'].astype(float)+use[f'core_T{9+l}'].astype(float))/2
        young=(use[f'core_T{e-1}'].astype(float)+use[f'core_T{e+1}'].astype(float))/2
        assert (ctrl-young>=20-1.e-5).all()
        for z,i in itertools.product(ZONES,[0,1]):
            use[f'{z}_{i}']=use[f'{z}_d{test+2*i}']
        wf=weights.loc[weights.assignment==screen+'F']
        wm=weights.loc[weights.assignment==screen+'M']
        assert set(wf.row).union(wm.row)<=set(use.row)
        for group,g in use.groupby('group'):
            f=g.row.isin(wf.row)
            m=g.row.isin(wm.row)
            for label,sel in {'both':f&m,'union':f|m,'pre':g.row.notna()}.items():
                q=g[sel]
                row=dict(screen=screen,group=group,arm=label,**joint(q))
                if label=='both' and screen=='w11':
                    for key in old.columns.drop("comparison"):
                        assert row[key]==old.loc[group,key],(key,row[key],old.loc[group,key])
                output.append(row)
            # Spatial exclusivity includes both comparison groups. Losing a locus to another arm
            # should not be counted as if we had expanded that arm.
            for label,eligible_windows in [('both',use[use.row.isin(wf.row)&use.row.isin(wm.row)]),('pre',use)]:
                sel=disjoint(eligible_windows)
                output.append(dict(screen=screen,group=group,arm=label+'_disjoint',**joint(sel[sel.group==group])))
        extras.append(use[['chrom','start','center','row','group','core_0','core_1','outer_0','outer_1','core_CAC','mid_CAC']].assign(screen=screen,passed_f=use.row.isin(wf.row),passed_m=use.row.isin(wm.row)))
    result=pd.DataFrame(output)
    write(result,'counts.tsv')
    write(pd.concat(extras),'all_screen_loci.tsv.gz')
    print(result.query("group=='KR' or screen=='w11'").round(3).to_string(index=False))
if __name__=='__main__':main()
