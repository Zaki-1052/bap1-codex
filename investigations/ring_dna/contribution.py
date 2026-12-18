# investigations/ring_dna/contribution.py
"""How much of the opposite DNA response can be assigned to the small RING1B subset?"""
from features import *
from scipy.stats import t as student

FULL=R/'investigations/counts/results'


def harmonize(x):
    # Preserve the lab's historical BED convention. Peak_Start in those analyses retains
    # the numeric one-based DiffBind value. coordinates() converted Peak_Start to 0-based.
    f=read(FULL/'adult_peaks_records.tsv.gz')
    y=coordinates('ub')
    y['start']+=1
    m=f[['source_idx',*COLUMNS,'Annotation']].merge(y,on=COLUMNS,validate='1:1')
    assert len(m)==len(f)==40497
    t=x[x.panel=='ub'].copy()
    keys=['row','center','chrom','direction','ring_direction','ctrl_ac','ctrl_me3','ac_direction']
    a=m.merge(t[keys],on=['row','center','chrom','direction'],validate='1:1')
    assert a.source_idx.is_unique
    a=a.set_index('row')
    print('summits with full tests',len(a),'of',len(t),flush=True)
    scores=read(FULL/'peaks_sex_batch_models.tsv.gz')
    for mark in ['mc','hmc','modc']:
        q=scores[scores.method.eq('edgeR')&scores.mark.eq(mark)].set_index('source_idx').loc[a.source_idx]
        assert np.isfinite(q.delta).all()
        a['full_'+mark]=q.delta.to_numpy()
        fixed=q.beta.isna()
        assert np.isfinite(q.q).all() and q.q[fixed].eq(1).all() and q.delta[fixed].eq(0).all()
        print(mark,'constant rows at q=1',int(fixed.sum()),flush=True)
        a['full_'+mark+'_call']=np.where(q.q.to_numpy()<.05,np.sign(q.beta.to_numpy()),0)
        assert np.isfinite(a['full_'+mark+'_call']).all()
    return a


def interval(y,log=False):
    values=np.log(y) if log else y
    spread=student.ppf(.975,18)*np.sqrt(18/19*np.sum((values[1:]-values[1:].mean())**2))
    q=values[0]+np.array([0,-spread,spread])
    return np.exp(q) if log else q


def compare(x,mask,event,extra):
    assert len(x)==len(mask)==len(event)
    marks=x.chrom.map({k:i for i,k in enumerate(AUTO)})
    a,b=mask,~mask
    def n(sub):
        q=np.bincount(marks[sub],minlength=19)
        return np.r_[q.sum(),q.sum()-q]
    na,nb=n(a),n(b)
    ha,hb=n(a&event),n(b&event)
    pa,pb=ha/na,hb/nb
    assert min(na)>0 and min(nb)>0
    d,l,h=interval(pa-pb)
    if min(ha)>0 and min(hb)>0:rr,rl,rh=interval(pa/pb,True)
    else:rr=pa[0]/pb[0] if pb[0]>0 else np.nan;rl=rh=np.nan
    if min(ha+hb)>0:share,sl,sh=interval(ha/(ha+hb))
    else:share=sl=sh=np.nan
    return dict(**extra,n=na[0],events=ha[0],ref_n=nb[0],ref_events=hb[0],rate=pa[0],ref_rate=pb[0],
                rate_difference=d,lo=l,hi=h,ratio=rr,rr_lo=rl,rr_hi=rh,share=share,share_lo=sl,share_hi=sh)


def main():
    x=properties()
    a=harmonize(x)
    results=[];averages=[]
    for panel in ['core','full','both']:
        z=x[x.panel.eq('ub')&x.direction.eq('gain')].copy().set_index('row')
        if panel!='core':
            z=z.join(a.filter(regex='^full_'),how='inner',validate='1:1')
        subset={'joint_gain':z.ring_direction.eq('gain'),
           'joint_no_ac':z.ring_direction.eq('gain')&~z.ctrl_ac,
           'joint_ac':z.ring_direction.eq('gain')&z.ctrl_ac,
           'joint_loss':z.ring_direction.eq('loss'),
           'all_no_ac':~z.ctrl_ac}
        for k,m in subset.items():
            for mark in FORMAT:
                core=z[f'core_adult_{mark}_all_d']
                first=z[f'core_adult_{mark}_B1_d']
                second=z[f'core_adult_{mark}_B2_d']
                if panel=='core':v=core
                else:
                    fmark='modc' if mark=='total' else mark
                    v=z['full_'+fmark]
                    call=z['full_'+fmark+'_call']
                meta=dict(panel=panel,group=k,mark=mark)
                if panel!='both':
                    for group,s in [('subset',m),('remainder',~m)]:
                        averages.append(dict(**meta,which=group,n=int(s.sum()),mean=v[s].mean(),median=v[s].median(),
                                             q10=v[s].quantile(.10),q90=v[s].quantile(.90)))
                for direction,sign in [('positive',1),('negative',-1)]:
                    def add(rule,event):
                        results.append(compare(z,m,event,dict(**meta,direction=direction,rule=rule)))
                    twice=(first*sign>5)&(second*sign>5)
                    if panel!='both':
                        add('point',v*sign>1e-6);add('five',v*sign>5)
                        if panel=='core':add('both_batches_five',twice)
                        else:add('edgeR',call*sign>0)
                    else:
                        add('both_batches_five_and_full_edgeR',twice&(call*sign>0))
                        add('both_five',(core*sign>5)&(v*sign>5))
    q=pd.DataFrame(results)
    write(q,TAB/'contribution.tsv',float_format='%.10g')
    write(pd.DataFrame(averages),TAB/'full_comparison.tsv',float_format='%.10g')
    print(q.query("mark=='total' and group in ['joint_gain','joint_no_ac'] and rule in ['both_batches_five','edgeR','both_batches_five_and_full_edgeR']")[
      ['panel','group','direction','rule','n','events','ref_n','ref_events','ratio','rr_lo','rr_hi','share','share_lo','share_hi']].round(3).to_string(index=False))


if __name__=='__main__':main()
