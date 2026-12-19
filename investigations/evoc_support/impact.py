# investigations/evoc_support/impact.py
"""Quantify representation and the change in previous estimates after excluding any FIX-overlapping features."""
from support_ledger import *
from scipy.stats import t as student
COUNTS=R/'investigations/counts/results'


def exposures():
    fix=read(TAB/'patch_placements.tsv').query("category=='fix'")
    w=pd.read_parquet(KEEP/'intervals.parquet',use_threads=False)
    w['touch']=overlap_mask(w,fix)
    assert w.loc[~w.touch,'fix_n'].sum()==0
    w['denominator']=w.nref.gt(0)
    w['all_missing']=w.nref.gt(0)&w.all_pools.eq(0)
    w['no3']=w.nref.gt(0)&w.seen3.eq(0)
    w['few']=w.nref.gt(0)&(w.nref>2*w.all_pools)
    w['direct']=w.nref.gt(0)&w.all_pools.gt(0)
    w['affected']=w.fix_n>0
    w['direction']=w.direction.fillna('na')
    rows=[]
    for (part,g),a in w.groupby(['section','direction']):
        for pop,b in [('all',a),('clean',a[a.clean])]:
            for label,m in [('entire',b),('in_FIX',b[b.affected]),('outside',b[~b.affected])]:
                rows.append(dict(unit=part,direction=g,panel=pop,positions=label,all_records=len(m),
                        records_with_CG=m.denominator.sum(),any_base_overlap=m.touch.sum(),no_shared=m.all_missing.sum(),
                        no_depth3=m.no3.sum(),fewer_than_half=m.few.sum(),at_least_one=m.direct.sum(),
                        adult_ten_none=m.adult_ten.eq(0).sum()))
    u=w[w.section=='gene']
    write(u[(u.affected|u.few)].sort_values(['chrom','start']),TAB/'incomplete_genes.tsv.gz')
    print(u.groupby('affected')[['denominator','all_missing','no3','few','direct']].sum())
    per=pd.DataFrame(rows)
    write(per,TAB/'interval_scope.tsv')
    for unit in ['peaks','genes']:
        y=read(COUNTS/f'adult_{unit}_records.tsv.gz',usecols=['source_idx','chrom','start','end','name','Annotation','new_sites'])
        # Use the half-open endpoints actually analyzed, preserving the earlier
        # one-base difference from the underlying GENCODE record.
        y['bound']=overlap_mask(y,fix)
        print('source',unit,len(y),'overlap',int(y.bound.sum()))
        write(y[y.bound],TAB/f'tested_{unit}.tsv')
        if unit=='peaks':peaks(y)
        else:genes(y)


def genes(y):
    v=read(COUNTS/'genes_sex_batch_equivalence.tsv.gz')
    a=y.merge(v[['source_idx','edge_opposed','modc_delta','total_inside_q_1','total_above_q_1']],on='source_idx',validate='1:1')
    assert len(a)==len(y) and a.edge_opposed.sum()==5560
    rows=[]
    for key,sel in [('all',a),('exclude_FIX',a[~a.bound])]:
        p=sel[sel.edge_opposed]
        rows.append(dict(panel=key,n=len(sel),opposite=len(p),within_one=p.modc_delta.abs().lt(1).sum(),
                         supported_inside=p.total_inside_q_1.lt(.05).sum(),supported_above=p.total_above_q_1.lt(.05).sum()))
    assert rows[0]['within_one']==3627 and rows[0]['supported_inside']==179
    write(pd.DataFrame(rows),TAB/'gene_consequences.tsv')


def peaks(y):
    t=read(COUNTS/'peaks_sex_batch_models.tsv.gz',usecols=['source_idx','method','mark','delta','q','beta'])
    t=t.query("method=='edgeR' and mark in ['mc','modc','hmc']")
    rows=[]
    for k,z in t.groupby('mark'):
        a=y.merge(z,on='source_idx',validate='1:1')
        assert len(a)==len(y)
        for label,s in [('all',a),('exclude_FIX',a[~a.bound])]:
            for direction in ['K119ub_Up','K119ub_Down']:
                sign=1 if direction.endswith('_Up') else -1
                u=s.Annotation.eq(direction);v=s.Annotation.eq('K119ub_Invariant')
                dep=s.q.lt(.05)&(s.beta*sign>0)
                cnt=[]
                for which in [u,v]:
                    ss=[]
                    for c in [None,*AUTO]:
                        valid=which if c is None else which&~s.chrom.eq(c)
                        ss.append([valid.sum(),(valid&dep).sum(),(valid&(s.delta*sign>1.e-7)).sum(),s.loc[valid,'delta'].mean()])
                    cnt.append(np.array(ss))
                h,b=cnt
                diff=h[:,3]-b[:,3]
                logr=np.log(h[:,1]/(h[:,0]-h[:,1]))-np.log(b[:,1]/(b[:,0]-b[:,1]))
                def hw(t):return student.ppf(.975,18)*np.sqrt(18/19*np.sum((t[1:]-np.mean(t[1:]))**2))
                rows.append(dict(label=label,mark=k,direction=direction,n_target=int(h[0,0]),n_ref=int(b[0,0]),
                     n_call=int(h[0,1]),n_call_ref=int(b[0,1]),n_any=int(h[0,2]),n_any_ref=int(b[0,2]),
                     OR=np.exp(logr[0]),lo=np.exp(logr[0]-hw(logr)),hi=np.exp(logr[0]+hw(logr)),
                     diff=diff[0],diff_lo=diff[0]-hw(diff),diff_hi=diff[0]+hw(diff)))
    result=pd.DataFrame(rows)
    write(result,TAB/'peak_consequences.tsv')
    print(result.query("direction=='K119ub_Up'").round(4).to_string(index=False))
    r=result.query("mark=='modc' and direction=='K119ub_Up' and label=='all'").iloc[0]
    assert r.n_target==16471 and r.n_ref==19085 and r.n_call==5467 and r.n_call_ref==2219


def main():
    exposures()
    s=read(TAB/'long_gaps.tsv')
    summary=s.groupby([s.overlap_gap,(s.fix_n>0).rename('touch_fix')],observed=True).agg(
          n=('start','size'),dyads=('nref','sum'),fix=('fix_n','sum'),dups=('duplication_n','sum'),
          w_pilot=('pilot_measured','sum')).reset_index()
    write(summary,TAB/'gaps.tsv')
    d=read(TAB/'per_library.tsv.gz')
    checked=read(TAB/'tabix.tsv')
    x=read(TAB/'focus.tsv')
    # Patch rows in the full ledger carry the contig name. The targeted
    # Tabix queries also carry a gene label and can revisit the same patch.
    fields=['section','chrom','start','end']
    mapping={'gene':'gene','patch':'fix','left':'left50000','right':'right50000','upstream_peak':'ub'}
    x['section']=x.section.map(mapping)
    assert x.section.notna().all()
    full=pd.read_parquet(KEEP/'intervals.parquet',use_threads=False)
    t=full[['section','chrom','start','end','fix_n','P12_calls','adult_calls','nref']].copy()
    current=x[x.section.isin(['gene','ub'])].merge(t,on=fields,suffixes=['','_ledger'],validate='1:1')
    assert len(current)==17
    for field in ['P12_calls','adult_calls','nref']:
        np.testing.assert_array_equal(current[field],current[field+'_ledger'])
    keys=current.loc[(current.section=='gene')&current.fix_n.gt(0),'key'].tolist()
    request=x[x.key.isin(keys)|~x.section.isin(['gene','ub'])]
    summary=request[fields+['key']].merge(d,on=fields,validate='m:1')
    assert len(summary)==len(request)
    pubs=summary.melt(id_vars=['key'],value_vars=tiles.BIO.sample_id,var_name='sample_id',value_name='packed')
    detail=checked.merge(pubs,on=['key','sample_id'],validate='1:1')
    assert len(detail)==16*len(request) and np.array_equal(detail.calls,detail.packed)
    print('matched all 17 original gene/peak totals, direct Tabix library checks',len(detail),
          'distinct regions',len(summary[fields].drop_duplicates()))



if __name__=='__main__':main()
