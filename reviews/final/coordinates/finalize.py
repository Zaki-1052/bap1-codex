# reviews/final/coordinates/finalize.py
"""Audit restored coordinates, retabulate local GST outcomes and corroborate both shapes."""
from common import *
from scipy.stats import t
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import legacy_gene_eligibility as check


def annotations():
    for stage in ['adult','P12']:
        for label in ['genes','peaks']:
            p=f'{stage}_{label}'
            src=read(HERE/(p+'.tsv.gz'),low_memory=False)
            b=bed(HERE/(p+'.bed.gz'))
            old=src[['chrom','zero_based_start','exclusive_end']].set_axis(COLUMNS,axis=1)
            assert len(src)==len(b)
            assert set(map(tuple,old.values))==set(map(tuple,b.values))
            assert (src.min_depth_original.gt(0)==src.archived).all()
            assert (src.min_depth_corrected.gt(0)==src.eligible).all()
            if label=='genes':
                genes=read(OUT/'genes.tsv.gz').set_index('gene_id').loc[src.gene_id]
                np.testing.assert_array_equal(genes[COLUMNS].to_numpy(),old.to_numpy())
            elif stage=='P12':assert (b.end-b.start==401).all()
            y=read(HERE/(p+'_effects.tsv.gz'),low_memory=False)
            assert len(y)==3*src.eligible.sum() and not y.duplicated(['mark','row_id']).any()
            changed=y.archived&(y.call!=y.original_call)
            print(stage,label,'n',len(src),'testable',src.eligible.sum(),'changed outcomes',changed.sum())
            for mark,v in y.groupby('mark'):
                assert (v.q.between(0,1)).all()
                assert (v.call==np.where(v.q<.05,np.sign(v.beta),0)).all()
                assert np.isfinite(v.effect).all()
                old=v[v.archived&~v.edge_added]
                np.testing.assert_allclose(old.effect,old.original_pp,atol=1.e-10)
            if label=='genes' and stage=='P12':
                # Determine whether the early stringent assignment changed.
                u=y.pivot(index='row_id',columns='mark',values='call')
                orig=y.pivot(index='row_id',columns='mark',values='original_call')
                print('P12 mCG lower/hmCG higher, before and after',
                      (orig.mc.eq(-1)&orig.hmc.eq(1)).sum(),(u.mc.eq(-1)&u.hmc.eq(1)).sum())
                diff=(u.mc.eq(-1)&u.hmc.eq(1))!=(orig.mc.eq(-1)&orig.hmc.eq(1))
                print('P12 joint screen membership changed',diff.sum())
            if stage=='adult' and label=='peaks':
                raw=y[y.Annotation.eq('K119ub_Up')]
                pos=raw.pivot(index='row_id',columns='mark',values='call')
                print('Joint 5mCG and modified gain counts in adult H2AK119ub gains')
                print(pd.crosstab(pos.mc==1,pos.modc==1))


def gst():
    a=read(HERE.parent/'eligibility_analyzed.tsv.gz')
    b=read(HERE/'gene_equivalence.tsv.gz')
    names=b[['name','chrom','start','end','exclusive_end','new_joint','mc_delta','hmc_delta','modc_delta','source_idx']]
    z=a.drop(columns=['mc_delta','hmc_delta','modc_delta','edge_opposed']).merge(
          names.rename(columns={'name':'gene'}),on=check.KEY,validate='1:1')
    assert len(z)==len(a) and z.gene.is_unique
    z['end']=z.exclusive_end
    z['width_bp']=z.end-z.start
    assert (z.start<z.kr_end).all() and (z.end>=z.kr_start).all()
    assert (z.start<z.gst_gene_end).all() and (z.end>=z.gst_gene_start).all()
    peak=read(M/'peaks/mecp2/MeCP2_annotated.txt',low_memory=False)
    peak=peak[peak.seqnames.isin(AUTO)&peak.SYMBOL.isin(z.gene)].copy().reset_index(drop=True)
    d=z.set_index('gene').loc[peak.SYMBOL].reset_index()
    clean=(peak.seqnames==d.chrom)&(peak.start<=d.end)&(peak.end>d.start)
    for mask in blacklists().values():
        assert not overlap_mask(z,mask).any()
        clean&=~overlap_mask(peak.rename(columns={'seqnames':'chrom'}).assign(start=peak.start-1),mask)
    z['n_local_clean']=peak[clean].groupby('SYMBOL').size().reindex(z.gene,fill_value=0).to_numpy()
    z['any_local_new']=z.n_local_clean>0
    z['gain_local_new']=z.gene.isin(peak.SYMBOL[clean&(peak.FDR<.05)&(peak.Fold>0)])
    z['edge_opposed']=z.new_joint
    print('Autosomal symbols with altered local inclusion',z.loc[z.any_local_new!=z.any_local_clean,'gene'].tolist())
    q=z[z.any_local_new].copy()
    # Preserve the original adjustment variables for comparison. Update gene
    # span and local peak counts. Check use of the newly counted CpGs as well.
    ref=read(HERE/'updated_gst.tsv').set_index('state').loc['local']
    assert list(check.cells(q.gain_local_new,q.edge_opposed))==[
        ref.joint_gain,ref.n_gain-ref.joint_gain,ref.joint_rest,ref.n_rest-ref.joint_rest]
    d=read(HERE/'adult_genes.tsv.gz',low_memory=False)
    q['corrected_sites']=q.source_idx.map(d[d.archived].set_index('source_idx').corrected_sites)
    assert q.corrected_sites.gt(0).all()
    estimates=[]
    for method in [[],['n_local_clean','width_bp','num_contexts'],['n_local_clean','width_bp','corrected_sites']]:
        def values(part):return check.estimands(part,'gain_local_new','edge_opposed',method)
        vals=values(q)
        minus=np.stack([values(q[q.chrom!=c]) for c in AUTO])
        hw=t.ppf(.975,18)*np.sqrt(18)*minus.std(0)
        a,n,b,m=vals[:4].astype(int)
        estimates.append(dict(method='+'.join(method) or 'all',n_bins=int(vals[8]),gain_joint=a,gain_n=n,rest_joint=b,rest_n=m,
                  percent_gain=vals[4],percent_rest=vals[5],difference=vals[6],low=vals[6]-hw[6],high=vals[6]+hw[6],
                  odds=np.exp(vals[7]),odds_low=np.exp(vals[7]-hw[7]),odds_high=np.exp(vals[7]+hw[7])))
    print(pd.DataFrame(estimates).round(4).to_string(index=False))
    write(pd.DataFrame(estimates),HERE/'gst_confirmed.tsv')
    write(q[check.KEY+['corrected_sites','n_local_clean','gain_local_new','new_joint','mc_delta','hmc_delta','modc_delta']],
          HERE/'gst_genes.tsv.gz',compression={'method':'gzip','mtime':0})
    pairs=[]
    md=read(R/'investigations/counts/results/adult_samples.tsv')
    raw=d[d.archived].set_index('source_idx').loc[q.source_idx]
    assert np.array_equal(raw.name,q.gene)
    for mark in ['mc','hmc','modc']:
        x=raw[md.sample_id+'_'+mark].to_numpy()*100./raw[md.sample_id+'_total_c'].to_numpy()
        v=x[q.gain_local_new.to_numpy()].mean(0)-x[~q.gain_local_new.to_numpy()].mean(0)
        delta=v[4:]-v[:4]
        m=delta.mean()
        assert np.isclose(m,ref[mark+'_delta'])
        gap=t.ppf(.975,3)*np.std(delta,ddof=1)/2
        pairs.append(dict(mark=mark,mean=m,low=m-gap,high=m+gap,**dict(zip(['F1','F2','M1','M2'],delta))))
    write(pd.DataFrame(pairs),HERE/'gst_pools.tsv')


def direct():
    table=read(HERE/'same_peak.tsv').set_index(['selection','mark','geometry','group','term'])
    observed=pd.read_parquet(HERE/'age_comparison.parquet',use_threads=False)
    audit=[]
    for (sel,group),x in observed[observed.covered].groupby(['selection','group']):
        for chem in ['mc','hmc','modc']:
            y=[]
            for window in ['full','summit']:
                a=x[[window+'_'+chem+'_'+str(j) for j in range(16)]].mean()
                diff=a.values.reshape(2,2,4).mean(2)
                v=diff[:,1]-diff[:,0]
                y.append(v)
                for term,est in zip(['P12','adult','interaction'],[v[0],v[1],v[1]-v[0]]):
                    np.testing.assert_allclose(est,table.at[(sel,chem,window,group,term),'value'],atol=1e-8)
            delta=y[0]-y[1]
            change=delta[1]-delta[0]
            np.testing.assert_allclose(change,table.at[(sel,chem,'full_minus_summit',group,'interaction'),'value'],atol=1e-8)
            audit.append(dict(selection=sel,group=group,metric=chem,n=len(x),full_age=y[0][1]-y[0][0],
                              summit_age=y[1][1]-y[1][0],delta=change))
    q=pd.DataFrame(audit)
    for (sel,m),z in q.groupby(['selection','metric']):
        a=z.set_index('group')
        z0=(a.at['gain','delta']-a.at['other','delta'])
        np.testing.assert_allclose(z0,table.at[(sel,m,'full_minus_summit','gain_vs_other','interaction'),'value'],atol=1.e-8)
    write(q,HERE/'paired_recheck.tsv')
    print('Age panel verified from all 16 library averages')


if __name__=='__main__':
    annotations()
    gst()
    direct()
