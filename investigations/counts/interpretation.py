# investigations/counts/interpretation.py
"""Pool model results, overlap with the historical calls, and equivalence of total modification."""
from regional_check import *
from compare import risks
from scipy.stats import t as student,false_discovery_control
from itertools import product

MARGINS=[.5,1.,2.]
DESIGNS=['sex','sex_batch']
HISTORICAL={'genes':'sex_batch','peaks':'sex'}


def get_models(unit,adjust,records,w):
    raw=read(OUTDIR/f'{unit}_{adjust}_models.tsv.gz')
    old=w.loc[(w.unit==unit)&(w.design==adjust)]
    for (mark,method),t in raw.groupby(['mark','method']):
        r=records.set_index('source_idx').loc[t.source_idx].reset_index()
        t=t.reset_index(drop=True)
        assert len(r)==len(t) and r.source_idx.equals(t.source_idx)
        if mark in ['mc','hmc']:np.testing.assert_allclose(100*r['new_'+mark+'_delta'],t.delta,atol=1.e-7)
        assert (t.q>=0).all() and (t.q<=1).all() and t.source_idx.is_unique
        np.testing.assert_allclose(false_discovery_control(t.p.to_numpy()),t.q,atol=1.e-7)
        yield mark,method,r,t
    for mark,t in old.groupby('mark'):
        d=t.reset_index(drop=True)
        assert records.source_idx.equals(d.source_idx)
        for method in ['fixed','scaled']:
            z=pd.DataFrame(dict(source_idx=d.source_idx,q=d['q_'+method],p=d['p_'+method],beta=d.beta,delta=d.new_diff*100))
            yield mark,method,records,z


def assay(unit,adjust,w):
    records=read(OUTDIR/f'adult_{unit}_records.tsv.gz')
    summary=[];rel=[]
    fields=['chrom','start','end','source_idx','name','Annotation','analysis','new_sites']
    save=records[fields].copy().set_index('source_idx')
    for mark,method,d,t in get_models(unit,adjust,records,w):
        assert len(t)==len(d)
        x=t.beta
        k=t.q<.05
        assert x[k].notna().all()
        meta=dict(unit=unit,design=adjust,method=method,mark=mark)
        save[mark+'_'+method+'_q']=t.set_index('source_idx').q
        save[mark+'_'+method+'_sign']=np.sign(t.set_index('source_idx').beta)
        if method=='percent':save[mark+'_delta']=t.set_index('source_idx').delta
        for label,sel in [('all',np.ones(len(d),bool)),('clean',d.analysis.to_numpy()),
                          ('large',d.new_sites.ge(1000).to_numpy())]:
            if not sel.any():continue
            a=t.delta[sel]
            y=t.delta[k&sel]
            row=dict(**meta,subset=label,n=int(sel.sum()),called=int((k&sel).sum()),
                   higher=int((k&sel&(x>0)).sum()),lower=int((k&sel&(x<0)).sum()),
                   mismatch_mean=int((k&sel&(np.sign(x)!=np.sign(t.delta))).sum()),
                   mean=a.mean(),median=a.median(),q10=a.quantile(.1),q90=a.quantile(.9),
                   positive=int((a>1.e-7).sum()),negative=int((a< -1.e-7).sum()),median_called_abs=np.abs(y).median(),
                   called_gt1=(np.abs(y)>1).sum(),called_gt2=(np.abs(y)>2).sum())
            if mark in ['mc','hmc']:
                previous=false_discovery_control(d[mark+'_p'].to_numpy())<.05
                row.update(prior=(sel&previous).sum(),prior_overlap=(k&sel&previous).sum())
            summary.append(row)
        if unit=='peaks':
            for lab in ['K119ub_Up','K119ub_Down']:
                for direction in ['positive','negative']:
                    sign=1 if direction=='positive' else -1
                    rel.append({**meta,'annotation':lab,'direction':direction,
                                **risks(d,lab,k&(np.sign(x)==sign))})
                    if method=='percent':
                        for rule,threshold in [('unthresholded',1.e-7),('one_point',1.),('five_points',5.)]:
                            rel.append({**meta,'method':rule,'annotation':lab,'direction':direction,
                                    **risks(d,lab,sign*t.delta>threshold)})
    return pd.DataFrame(summary),pd.DataFrame(rel),save.reset_index()


def bounded(p):
    p=np.asarray(p)
    assert np.min(p)>=0 and (np.max(p)<=1) and np.isfinite(p).all()
    return false_discovery_control(p)


def equivalence(unit,adjust,record):
    data=read(OUTDIR/f'{unit}_{adjust}_models.tsv.gz').query("method=='percent'").set_index(['mark','source_idx'])
    index=data.loc['modc'].index
    s=data.loc['modc'].reindex(index)
    f=data.loc['share'].reindex(index)
    pdown=np.where(f.beta.isna(),1.,student.cdf(f.beta/f.se,f.df))
    out=record.set_index('source_idx').loc[index,['chrom','start','end','name','Annotation','analysis','new_sites','mc_delta','hmc_delta']].copy()
    out['share_test']=index.isin(data.loc['share'].index)
    out['modc_delta']=s.delta
    out['share_delta']=f.delta
    out['share_lower_q']=bounded(pdown)
    # Ineligible or invariant rows are never called equivalent. Retain them in the full family.
    out['total_hi']=s.beta+student.ppf(.95,s.df)*s.se
    out['total_lo']=s.beta-student.ppf(.95,s.df)*s.se
    out['edge_opposed']=(record.set_index('source_idx').loc[index].eval(
        'mc_edgeR_q < .05 and hmc_edgeR_q < .05 and mc_edgeR_sign > 0 and hmc_edgeR_sign < 0'))
    groups={'all':np.ones(len(s),bool),'clean':out.analysis.to_numpy(),'share_eligible':out.share_test.to_numpy(),
            'opposing_calls':out.edge_opposed.to_numpy(),'large':out.new_sites.ge(1000).to_numpy()}
    if unit=='peaks':
        for a in out.Annotation.unique():groups[a]=out.Annotation.eq(a).to_numpy()
    records=[]
    for margin in MARGINS:
        p=np.where(s.beta.isna(),1.,np.maximum(student.cdf((s.beta-margin)/s.se,s.df),
                                             student.sf((s.beta+margin)/s.se,s.df)))
        q=bounded(p)
        joint=bounded(np.maximum(p,pdown))
        low=bounded(np.where(s.beta.isna(),1.,student.cdf((s.beta+margin)/s.se,s.df)))
        high=bounded(np.where(s.beta.isna(),1.,student.sf((s.beta-margin)/s.se,s.df)))
        target=q<.05
        assert not np.any(target&((high<.05)|(low<.05)))
        assert np.array_equal((out.total_lo> -margin)&(out.total_hi<margin),p<.05)
        for tag,v in [('total_inside',q),('lower_share_inside',joint),('total_below',low),('total_above',high)]:
            out[f'{tag}_q_{margin:g}']=v
        for name,sel in groups.items():
            if not sel.any():continue
            d=out.modc_delta.to_numpy()
            assess=target|(high<.05)|(low<.05)
            row=dict(unit=unit,design=adjust,margin=margin,subset=name,n=sel.sum(),
                point_inside=((np.abs(d)<margin)&sel).sum(),above=((high<.05)&sel).sum(),
                below=((low<.05)&sel).sum(),inside=(target&sel).sum(),unresolved=(~assess&sel).sum(),
                unadjusted_inside=((p<.05)&sel).sum(),eligible_share=(out.share_test&sel).sum(),
                lower_share=((out.share_lower_q<.05)&sel).sum(),joint=((joint<.05)&sel).sum())
            records.append(row)
    write(out.reset_index(),OUTDIR/f'{unit}_{adjust}_equivalence.tsv.gz',float_format='%.10g')
    return pd.DataFrame(records)


def joint(record,unit,adjust):
    rows=[]
    masks={'all':np.ones(len(record),bool),'clean':record.analysis}
    if unit=='peaks':
        for key in record.Annotation.unique():masks[key]=record.Annotation.eq(key)
    for label,method in product(masks,['edgeR','percent','asin','fixed','scaled']):
        t=record.loc[masks[label]]
        m=t['mc_'+method+'_q']<.05
        h=t['hmc_'+method+'_q']<.05
        for j,k in product([-1,1],repeat=2):
            mp=(t.mc_delta*j>1.e-7)&(t.hmc_delta*k>1.e-7)
            row=dict(unit=unit,design=adjust,subset=label,method=method,n=len(t),m=j,h=k,means=mp.sum(),
                     both=(m&h).sum(),both_matching=(mp&m&h).sum())
            for name in ['modc','share']:
                if name+'_'+method+'_q' not in t:continue
                passed=t[name+'_'+method+'_q']<.05
                sign=t[name+'_'+method+'_sign']
                for a,tag in [(1,'up'),(-1,'down')]:
                    row[name+'_'+tag]=(mp&m&h&passed&(sign==a)).sum()
            rows.append(row)
    return pd.DataFrame(rows)


def rankings(record,design):
    source=read(R/'investigations/progression/results/switch_quintile_ids.tsv.gz').query("population=='P12_both'")
    v=read(R/'investigations/progression/results/switch_genes.tsv.gz')
    paired=source[['id','group']].merge(v[['id',*COLUMNS,'name']],validate='one_to_one')
    y=paired.merge(record,on=[*COLUMNS,'name'],validate='one_to_one')
    assert len(y)==len(source)==1221
    rows=[]
    for group,d in y.groupby('group'):
        for method in ['edgeR','percent','asin','fixed','scaled']:
            sig=(d['mc_'+method+'_q']<.05)&(d['hmc_'+method+'_q']<.05)
            direct=(d.mc_delta>0)&(d.hmc_delta<0)
            retain=(d.mc_delta<0)&(d.hmc_delta>0)
            rows.append(dict(design=design,group=group,method=method,n=len(d),
                          reverse=(sig&direct).sum(),retain=(sig&retain).sum(),point_reverse=direct.sum(),
                          point_retain=retain.sum(),m_mean=d.mc_delta.mean(),h_mean=d.hmc_delta.mean(),s_mean=d.modc_delta.mean()))
    return pd.DataFrame(rows)


def main():
    w=read(OUTDIR/'wald_coefficients.tsv.gz')
    sums=[];enrichment=[];eq=[];joints=[];qnt=[]
    for unit,adjust in product(['genes','peaks'],DESIGNS):
        a,b,c=assay(unit,adjust,w)
        sums.append(a);enrichment.append(b)
        pairs=equivalence(unit,adjust,c)
        eq.append(pairs)
        joints.append(joint(c,unit,adjust))
        if unit=='genes':qnt.append(rankings(c,adjust))
        print(unit,adjust,flush=True)
    for name,frames in [('models',sums),('enrichment',enrichment),('equivalence',eq),('joint',joints),('quintiles',qnt)]:
        d=pd.concat(frames,ignore_index=True)
        write(d,OUTDIR/f'{name}.tsv',float_format='%.11g')
        if name=='equivalence':
            print(d.query("subset in ['all','opposing_calls'] and design=='sex_batch'").to_string(index=False),flush=True)
        if name=='quintiles':print(d.query("method=='edgeR' and design=='sex_batch'").to_string(index=False))


if __name__=='__main__':main()
