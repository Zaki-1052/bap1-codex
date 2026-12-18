# investigations/nuclear/phenotypes.py
"""Compare quantitative signals without selecting on a Bap1 contrast."""
from intervals import *
from scipy.stats import spearmanr,pearsonr
import sys
sys.path.insert(0,str(R/'investigations/development/code'))
from external_contrasts import test,compare
META=qc_samples()
REGIONS=['enh','gene','ac','lab','hgd','etv_ac']
SEX=META.sex+'_'+META.batch.astype(str)

def attach():
    x=read(TAB/'site_values.tsv.gz')
    z=read(TAB/'zhao_signal.tsv.gz')
    assert x[COLUMNS+['panel','source_index']].equals(z[COLUMNS+['panel','source_index']])
    z=z[list(EXTERNAL)].rename(columns={k:'public_'+k for k in EXTERNAL})
    sites=[]
    for a in REGIONS:
        t=read(TAB/f'{a}_loci.tsv.gz')
        t['panel']=a
        t['source_index']=t.index
        sites.append(t)
    q=pd.concat([x,z],axis=1)
    extra=pd.concat(sites,ignore_index=True)
    only=[k for k in extra.columns if k not in q]
    d=q.merge(extra[['panel','source_index',*COLUMNS,*only]],on=['panel','source_index',*COLUMNS],validate='one_to_one',how='left')
    assert len(q)==len(d) and d.autosomal.eq(True).all()
    d[ecolumns()]=100*d[ecolumns()]
    return d

def masks(d):
    ok=d.clean
    etv=d.panel.eq('etv_ac')&ok
    groups={'etv_loss':etv&d.direction.eq('loss'),'etv_gain':etv&d.direction.eq('gain')}
    for k in ['loss','gain']:
        groups[k+'_no_TSS']=groups['etv_'+k]&~d.tss_inside&~d.cgi
        groups[k+'_no_domain']=groups['etv_'+k]&~overlap_mask(d,d[d.panel.eq('enh')])
    for k in ['enh','gene','ac','lab','hgd']:groups[k]=d.panel.eq(k)&ok
    for k in ['strong','weak','NC']:groups[k]=groups['enh']&d.group.eq(k)
    groups['ac_long']=groups['ac']&(d.width>100000)
    groups['ac_short']=groups['ac']&(d.width<=100000)
    groups['enh_lab']=groups['enh']&overlap_mask(d,d[d.panel.eq('lab')])
    groups['enh_other']=groups['enh']&~groups['enh_lab']
    return groups
PAIRS=[('etv_loss','etv_gain'),('loss_no_TSS','gain_no_TSS'),('loss_no_domain','gain_no_domain'),('enh','gene'),
       ('strong','NC'),('weak','NC'),('strong','weak'),('ac_long','ac_short'),('enh_lab','enh_other'),
       ('lab','gene'),('enh','hgd')]

def batches(t):
    m=t.copy()
    label=read(R/'investigations/variant/results/bam_metadata.tsv').set_index('track')
    idx=m.track.isin(label.index)
    m.loc[idx,'batch']=m.loc[idx,'track'].map(label.flowcell_lane)
    q=m.mark.eq('atac')&m.stage.eq('adult')
    names=read(R/'investigations/fragments/results/ATAC_libraries.tsv').set_index('public_name')
    m.loc[q,'batch']=m.loc[q].apply(lambda v:names.loc['ATAC'+v.condition+str(v.replicate),'collection_date'],axis=1)
    return m
def assays(y,t):
    for name,q in t.groupby('mark'):
        info={}
        for age,s in q.groupby('stage'):
            info[age]=test(y[s.index],s.condition.eq('mut').to_numpy(),s.batch)
            yield name,age,info[age]
        for phase in info:
            if phase!='adult' and 'adult' in info:yield name,'adult_minus_'+phase,compare(info,phase,'adult')
def dna_effect(y):
    stats={}
    for age,m in META.groupby('stage'):
        stats[age]=test(y[m.index],m.condition.eq('mutant'),SEX[m.index])
        yield age,stats[age]
    yield 'adult_minus_P12',compare(stats,'P12','adult')

def raw_effects(d,t):
    out={}
    for (m,age),q in t.groupby(['mark','stage']):
        a=d[q.loc[q.condition.eq('mut'),'track']].mean(axis=1)
        b=d[q.loc[q.condition.eq('ctrl'),'track']].mean(axis=1)
        out[f'{age}_{m}']=np.log2((a+.25)/(b+.25))
        out[f'{age}_{m}_base']=np.log2(b+.25)
    for age,q in META.groupby('stage'):
        c=q[q.condition.eq('control')]
        k=q[q.condition.eq('mutant')]
        sm={}
        for m in ['mc','hmc']:
            a=d[k.sample_id+'_'+m].mean(axis=1)
            b=d[c.sample_id+'_'+m].mean(axis=1)
            out[f'{age}_{m}']=a-b
            out[f'{age}_{m}_base']=b
            sm[m]=(a,b)
        out[age+'_sum']=out[age+'_mc']+out[age+'_hmc']
        out[age+'_share']=100*(sm['hmc'][0]/(sm['mc'][0]+sm['hmc'][0])-sm['hmc'][1]/(sm['mc'][1]+sm['hmc'][1]))
    return pd.DataFrame(out)

def measurement(d,t,sel):
    protein=d[t.track].to_numpy(float)
    dna=d[ecolumns()].to_numpy(float).reshape(len(d),16,2)
    assert np.nanmax(dna.sum(axis=2))<100.2
    ref=sel&(d.ncg>=3)
    x=dna[ref].mean(0)
    vals=dict(mc=x[:,0],hmc=x[:,1],sum=x.sum(axis=1),share=x[:,1]/x.sum(axis=1)*100)
    lib=dict(signal=protein[sel].mean(0),log=np.log2(protein[sel]+.25).mean(0))
    assert np.isfinite(x).all() and lib['signal'].min()>0
    return lib,vals

def summary(d,t,groups):
    librows=[];records=[]
    for label,sel in groups.items():
        lib,vals=measurement(d,t,sel)
        sub=t[['track','stage','mark','condition','batch']].copy()
        librows.append(sub.assign(panel=label,n=sel.sum(),value=lib['signal'],log_value=lib['log']))
        for m,z in vals.items():
            sub=META[['sample_id','stage','condition','batch']].rename(columns={'sample_id':'track'})
            librows.append(sub.assign(mark=m,panel=label,n=(sel&(d.ncg>=3)).sum(),value=z))
    for i,j in [(g,None) for g in groups]+PAIRS:
        left,v=measurement(d,t,groups[i])
        if j:right,w=measurement(d,t,groups[j])
        head=dict(group1=i,group0=j or 'none',n1=groups[i].sum(),n0=groups[j].sum() if j else 0)
        for typ,z in left.items():
            y=np.log2(z) if typ=='signal' else z
            if j:y=y-(np.log2(right[typ]) if typ=='signal' else right[typ])
            for m,age,est in assays(y,t):
                records.append(dict(**head,method=typ,mark=m,age=age,**est))
        head.update(n1=(groups[i]&(d.ncg>=3)).sum(),n0=(groups[j]&(d.ncg>=3)).sum() if j else 0)
        for m,a in v.items():
            y=a-w[m] if j else a
            for age,est in dna_effect(y):
                additional={}
                if age=='adult':
                    mut=y[12:];ctrl=y[8:12]
                    additional=dict(B1=(mut-ctrl)[::2].mean(),B2=(mut-ctrl)[1::2].mean())
                records.append(dict(**head,method='mean',mark=m,age=age,**est,**additional))
    write(pd.concat(librows),TAB/'phenotype_libraries.tsv.gz')
    q=pd.DataFrame(records)
    write(q,TAB/'phenotype_effects.tsv.gz')
    return q

def main():
    d=attach()
    t=batches(MARKS)
    groups=masks(d)
    check=d[groups['etv_loss']|groups['etv_gain']].copy()
    print('ED9c',len(check),flush=True)
    for p in [0.,.02,.05,.1]:
        good=(check.public_etv+p>0)&(check.public_d8+p>0)
        score=np.log2((check.public_etv[good]+p)/(check.public_d8[good]+p))
        print('H3K27ac track agreement',p,good.sum(),spearmanr(check.logFC[good],score).statistic,int((check.logFC[good]*score>0).sum()))
    x=raw_effects(d,t)
    info=d[[*COLUMNS,'panel','source_index','clean','locus','logFC','group','direction','nref','ncg']+[k for k in d if k.startswith('public_')]]
    write(pd.concat([info,x],axis=1),TAB/'locus_effects.tsv.gz',float_format='%.10g')
    result=[]
    for key,v in groups.items():
        for col in x.columns:
            y=x[col][v&((d.ncg>=3) if col.split('_')[1] in ['mc','hmc','sum','share'] else True)].dropna()
            result.append(dict(group=key,measurement=col,n=len(y),positive=y.gt(0).sum(),negative=y.lt(0).sum(),
                     mean=y.mean(),median=y.median(),p25=y.quantile(.25),p75=y.quantile(.75)))
    write(pd.DataFrame(result),TAB/'locus_summary.tsv')
    r=summary(d,t,groups)
    print(r.query("group1 in ['etv_loss','etv_gain','strong','enh'] and group0 in ['none','NC','gene','etv_gain'] and method!='log' and age=='adult'").pivot(index=['group1','group0'],columns='mark',values='delta').round(3).to_string())
if __name__=='__main__':main()

