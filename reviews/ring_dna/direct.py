# reviews/ring_dna/direct.py
"""Rebuild the four control-activity strata from the supplied peaks and original sample Tabix files."""
from common import *
from contextlib import ExitStack
import bioframe as bf
import pysam
import statsmodels.api as sm
from itertools import product

DST=Path(__file__).resolve().parent
DPA=L/'workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep'
UB=M/'peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt'
RING=one(DPA,'*diffbind_results_ap.txt')
AC=L/'workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed'
SOURCE=R/'investigations/ring_dna/results'
LOCATIONS=[*blacklists().values()]
IDs=read(R/'manifests/evoc_samples.tsv')[['sample_id','stage','condition','sex','batch']]
GROUPS=['both_active','both_other','ub_active','ub_other']


def clear(q):
    mask=pd.concat(LOCATIONS,ignore_index=True)
    n=bf.count_overlaps(q[COLUMNS],mask)
    assert np.array_equal(n.start,q.start)
    return n['count'].eq(0).to_numpy()


def peaks(src):
    x=pd.read_csv(src,sep='\t')
    x['chrom']=x.Peak_Chr
    x['start']=x.Peak_Start-1
    x['end']=x.Peak_End
    x=x[x.chrom.isin(AUTO)].copy()
    x['row']=np.arange(len(x))
    assert x.width.eq(x.end-x.start).all()
    ok=clear(x)
    return x[ok].copy().reset_index(drop=True)


def eligible():
    ub=peaks(UB);ring=peaks(RING)
    # Selection uses the actual consensus columns with strict positive fold for a gain.
    u=ub[(ub.FDR<.05)&(ub.Fold>0)&(ub.Summit_Chr==ub.chrom)&((ub.Summit_End-ub.Summit_Start)==400)].copy()
    assert u.Summit_Start.notna().all() and u.Summit_Start.mod(1).eq(0).all()
    u['center']=u.Summit_Start.astype(int)+199
    q=u[(u.start<=u.center)&(u.center<u.end)&~u.duplicated(['chrom','center'],keep=False)].copy()
    q=q[clear(q.assign(start=q.center-2000,end=q.center+2001))]
    emp=q[['row','chrom','center']].assign(start=q.center,end=q.center+1).reset_index(drop=True)
    r=ring[(ring.FDR>=.05)|(ring.Fold>0)].copy()
    joined=bf.overlap(emp,r[COLUMNS+['FDR','Fold']],how='inner')
    assert joined.row.is_unique
    on=bed(AC)
    act=bf.count_overlaps(joined[COLUMNS],on)['count']>0
    for k in (-1,1):
        shift=bf.count_overlaps(joined[COLUMNS],on.assign(start=on.start+k,end=on.end+k))['count']>0
        print('acetylation with one bp offset',k,'changed',int((shift!=act).sum()))
    new=joined.FDR_.lt(.05)
    joined['group']=np.select([act&new,new,act],GROUPS[:3],GROUPS[3])
    return joined[['row','chrom','center','group']].sort_values(['chrom','center']).reset_index(drop=True)


def query(h,r):
    cov={}
    for s in h.fetch(r.chrom[3:],int(r.center)-2004,int(r.center)+2005):
        c,start,total,m,hm,unmod,n,strand=s.split('\t')
        assert c==r.chrom[3:] and strand=='.'
        p=int(start)-1
        d=abs(p-r.center)
        if d>2000 or 200<d<=500:continue
        v=int(total);t=v+int(unmod)
        if t==0:continue
        assert v<=t<=int(n) and int(m)+int(hm)<=v and p not in cov
        # A single high-statistic reference, minimal dependence on the original matrices.
        cov[p]=(v,t)
    return cov


def counts():
    y=eligible()
    print('clean before coverage',y.groupby('group').size())
    assert IDs.stage.tolist()==['P12']*8+['adult']*8
    assert IDs.condition.tolist()==(['control']*4+['mutant']*4)*2
    files=[]
    values=[];details=[]
    with ExitStack() as opened:
        for a in IDs.itertuples():
            d=P/('bigwig/quant_CG' if a.stage=='P12' else 'quant_CG_adult')
            f=d/(a.sample_id+'.genome.modc_quant.tsv.gz')
            h=opened.enter_context(pysam.TabixFile(str(f)))
            assert h.header[0]=='# Chrom Start num_modC num_mC num_hmC num_C num_total strand'
            files.append(h)
        for j,r in enumerate(y.itertuples()):
            got=[query(h,r) for h in files]
            loc=sorted(set.intersection(*(set(d) for d in got)))
            core=[p for p in loc if abs(p-r.center)<=200]
            flank=[p for p in loc if abs(p-r.center)>500]
            if not core or not flank:continue
            a=np.array([[d[p] for d in got] for p in core],float)
            T=100.*a[:,:,0]/a[:,:,1]
            weighting=100.*a[:,:,0].sum(0)/a[:,:,1].sum(0)
            broad=np.array([[d[p] for d in got] for p in flank],float)
            F=(100.*broad[:,:,0]/broad[:,:,1]).mean(0)
            before=T.mean(0)
            values.append(np.stack([before,weighting,F]))
            details.append(dict(row=r.row,group=r.group,chrom=r.chrom,center=r.center,used=len(core),flank=len(flank)))
            if j%500==0:print(j,r.chrom,len(values),flush=True)
    df=pd.DataFrame(details)
    obs=np.stack(values)
    q=read(SOURCE/'group_summits.tsv.gz').query("panel=='ub'").set_index('row')
    assert set(df.row)==set(q.index)
    q=q.loc[df.row]
    for k in ('center','chrom','group'):np.testing.assert_array_equal(q[k],df[k])
    np.testing.assert_array_equal(q.N_core,df.used)
    for j,lab in enumerate(['P12_ctrl','P12_mut','adult_ctrl','adult_mut']):
        np.testing.assert_allclose(obs[:,0,4*j:4*j+4].mean(1),q['total_'+lab],atol=1e-5)
    print('all labels and per-group peak means match',len(df),flush=True)
    return df,obs


def summaries(df,values):
    records=[];diag=[]
    for i,mode in enumerate(['equal_CGs','pooled_counts','flanks']):
        samples=values[:,i]
        weights=np.ones(len(df))
        for scheme,w in [('equal_summits',weights),('eligible_CGs',df.flank.values if i==2 else df.used.values)]:
            m={k:np.average(samples[df.group==k],axis=0,weights=w[df.group==k]) for k in GROUPS}
            m['ac_gap_both']=m['both_active']-m['both_other']
            m['ac_gap_ub']=m['ub_active']-m['ub_other']
            m['difference']=m['ac_gap_both']-m['ac_gap_ub']
            for group,y in m.items():
                head=dict(summarize=mode,weight=scheme,group=group)
                row=dict(**head,**dict(zip(IDs.sample_id,y)))
                for name,d in IDs.groupby('stage'):
                    cov=['condition','sex']+(['batch'] if name=='adult' else [])
                    design=sm.add_constant(pd.get_dummies(d[cov].astype(str),drop_first=True,dtype=float))
                    model=sm.OLS(y[d.index],design).fit()
                    k='condition_mutant'
                    row[name]=model.params[k]
                    row[name+'_lo'],row[name+'_hi']=model.conf_int().loc[k]
                records.append(row)
                a=y[8:12]
                b=y[12:16]
                for title,wt in [('batch',[-1,1,-1,1]),('sex',[-1,-1,1,1]),('cross',[1,-1,-1,1])]:
                    diag.append(dict(**head,contrast=title,control=a@np.asarray(wt)/2,mutant=b@np.asarray(wt)/2))
                for j,vec in enumerate(product([-1,1],repeat=4)):
                    diag.append(dict(**head,contrast='assignment'+str(j),delta=(b-a)@vec/4))
    s=pd.DataFrame(records)
    d=pd.DataFrame(diag)
    old=read(SOURCE/'group_interaction.tsv.gz').query("region=='core' and panel=='ub' and metric=='mean' and mark=='total' and spec=='main'")
    reference=s.query("summarize=='equal_CGs' and weight=='equal_summits'")
    old=old.set_index('group').loc[reference.group]
    for k in ['P12','adult','adult_lo','adult_hi']:
        np.testing.assert_allclose(old[k],reference[k],atol=2e-5)
    write(s,DST/'effects.tsv')
    write(d,DST/'diagnostics.tsv')
    print(s[s.group.isin(['difference','ac_gap_both'])][['summarize','weight','group','P12','adult','adult_lo','adult_hi']].round(3).to_string(index=False))
    print(d.query("summarize=='equal_CGs' and weight=='equal_summits' and group in ['difference','ac_gap_both'] and "
                  "contrast in ['batch','sex','cross']").round(3).to_string(index=False))


if __name__=='__main__':
    df,obs=counts()
    records=pd.concat([df,pd.DataFrame(obs[:,0],columns=IDs.sample_id)],axis=1)
    write(records,DST/'direct_summits.tsv.gz',float_format='%.10g')
    summaries(df,obs)
