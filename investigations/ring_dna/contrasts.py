# investigations/ring_dna/contrasts.py
"""Compare the strata of dual RING1B and H2AK119ub gains using crossed contrasts."""
from features import *
from cross import chromosome_means,estimates
from scipy.stats import t as student
from itertools import product

LAB_NAMES=['core','near','flank','spatial']
FEATURES=['ub_Fold','ring_Fold','q30_near_primary_d','q30_near_earlier_batch_d','unique_near_primary_d','unique_near_earlier_batch_d',
          'near_adult_ring_c','near_adult_ring_d','near_adult_ub_c','near_adult_ub_d','near_adult_ac_c','near_adult_ac_d',
          'near_adult_me3_c','near_adult_me3_d','near_adult_atac_c','near_adult_atac_d',
          'near_adult_k36me2_c','near_adult_k36me2_d','near_adult_z_c','near_adult_z_d',
          'near_P12_ub_c','near_P12_ub_d','near_P12_me3_c','near_P12_me3_d','near_P12_ac_c','near_P12_ac_d',
          'near_adult_gst_d','pc_adult_c','pc_adult_d','distance_island','cpg','gc','tss_dist',
          'gains_10000','gains_50000','visible_500','ctrl_ac','ctrl_me3','young_ac','young_me3',
          'Gu_core_WT','Gu_core_a1','Gu_core_a2','Gu_core_dN','Gu_core_delta_lab']


def robust(x,sign=1,mode='both'):
    """Read evidence from the primary libraries, plus one additional collection. No DNA selection."""
    def supported(method,window):
        key=f'{method}_{window}_'
        return (x[key+'primary_strict']==sign)&(x[key+'earlier_batch_d']*sign>0)
    if mode=='both':return supported('q30','near')&supported('unique','near')
    if mode=='4k':return supported('q30','local')&supported('unique','local')
    if mode=='replication':return (x.q30_near_earlier_batch_d*sign>0)&(x.unique_near_earlier_batch_d*sign>0)
    if mode=='H2A':
        return (x.near_adult_ub_0_d>0)&(x.near_adult_ub_1_d>0)&robust(x,sign)
    raise ValueError(mode)


def regions(x):
    base=x.ub_direction.eq('gain')
    ac=x.ctrl_ac
    tests={
        'all':np.ones(len(x),bool),
        'counts':(x.N_core>=3)&(x.N_flank>=6),
        'single':x.isolated,
        'visible':x.visible_200.eq(1),
        'distant':(~x.cgi)&(x.tss_dist>2000),
        'near_island':x.distance_island<=2000,
        'no_chr6_8_9':~x.chrom.isin(['chr6','chr8','chr9']),
        'joint_Gu':x.gu_N_core>0,
        'other_gains_10k':x.gains_10000.ge(1),
        'unclustered':x.gains_10000.eq(0)
    }
    for panel in PANELS:
        keep=base&x.panel.eq(panel)
        for state,region,case in [
            ('gain',x.ring_direction.eq('gain'),1),('loss',x.ring_direction.eq('loss'),-1),
            ('other',x.ring_direction.eq('other'),0),('none',x.ring_direction.eq('none'),0),
            ('all_other',~x.ring_direction.eq('gain'),0)]:
            if not (region&keep).any():continue
            control=keep&region
            groups={**tests}
            if case:
                for mode in ['both','4k','replication','H2A']:groups['raw_'+mode]=robust(x,case,mode)
            for name,cut in groups.items():
                for activity,s in [('any',np.ones(len(x),bool)),('control_ac',ac),('no_control_ac',~ac)]:
                    members=control&cut&s
                    if members.any():yield (panel,state,name,activity),np.flatnonzero(members)
            for activity,s in [('loss_ac',x.ac_direction.eq('loss')),('no_peak_ac',x.ac_direction.eq('none')),
                         ('young_ac',x.young_ac),('no_young_ac',~x.young_ac),('ctrl_me3',x.ctrl_me3),
                         ('ctrl_neither',~x.ctrl_me3&~x.ctrl_ac),('ac_me3',ac&x.ctrl_me3)]:
                members=control&s
                if members.any():yield (panel,state,'all',activity),np.flatnonzero(members)


def frequency(x,ix,m):
    """Sign frequencies and >5 point changes recovered separately in each of the two DNA batches."""
    a=m[ix,0]
    a=(a[:,12:]-a[:,8:12])
    b1,b2=a[:,::2].mean(1),a[:,1::2].mean(1)
    y=a.mean(1)
    cols={}
    for j,mark in enumerate(FORMAT):
        for label,s in [('up',1),('down',-1)]:
            cols[mark+'_'+label]=(y[:,j]*s>1e-6).astype(float)
            for t in (0,2,5,10):
                cols[mark+'_'+label+'_both'+str(t)]=((b1[:,j]*s>t+1.e-6)&(b2[:,j]*s>t+1.e-6)).astype(float)
    return pd.DataFrame(cols)


def contrast_map(sets):
    for panel in PANELS:
        for state in ['gain','loss','other','none','all_other']:
            for flag in ['all','counts','single','visible','raw_both','raw_4k','raw_replication','raw_H2A',
                         'distant','near_island','no_chr6_8_9','joint_Gu','other_gains_10k','unclustered']:
                for p,q in [('control_ac','no_control_ac'),('loss_ac','no_peak_ac'),('young_ac','no_young_ac')]:
                    a=(panel,state,flag,p);b=(panel,state,flag,q)
                    if a in sets and b in sets:yield 'activity',a,b
        for t,w in [('gain','other'),('gain','loss'),('gain','none'),('gain','all_other'),('loss','other')]:
            for cat in ['any','control_ac','no_control_ac','loss_ac','no_peak_ac','young_ac','no_young_ac','ctrl_me3','ctrl_neither']:
                for sel in ['all','counts','single','visible','distant','near_island','no_chr6_8_9','joint_Gu']:
                    a=(panel,t,sel,cat);b=(panel,w,sel,cat)
                    if a in sets and b in sets:yield 'ring',a,b


def jack(chrom,frame):
    cmap=pd.Categorical(chrom,categories=AUTO).codes
    val=np.zeros((19,frame.shape[1]))
    n=np.bincount(cmap,minlength=19)
    np.add.at(val,cmap,frame)
    assert np.isfinite(val).all()
    sums=np.vstack([val.sum(0),val.sum(0)-val])
    denom=np.r_[len(cmap),len(cmap)-n][:,None]
    return np.divide(sums,denom,out=np.full_like(sums,np.nan),where=denom>0)


def interval(values):
    u=values[1:]
    margin=student.ppf(.975,18)*np.sqrt((18/19)*np.sum((u-u.mean(0))**2,axis=0))
    return values[0],values[0]-margin,values[0]+margin


def report(y,m,features,labels,counts):
    all_rows=[];risk=[];parts=[]
    label=['panel','ring','sensitivity','activity']
    slices=[];keys=[]
    for group,ix in labels.items():
        key=dict(zip(label,group))
        key.update(n=len(ix),n_chr=y.chrom.iloc[ix].nunique(),centers=y.N_core.iloc[ix].sum(),category='group',
                   ring_ref='',activity_ref='',n_ref=0)
        keys.append(key)
        slices.append(m[ix].mean(axis=0))
        freq=frequency(y,ix,m)
        data=m[ix,:,12:].mean(2)-m[ix,:,8:12].mean(2)
        v=jack(y.chrom.iloc[ix],data.reshape(len(ix),-1)).reshape(20,4,3)
        w=jack(y.chrom.iloc[ix],freq.values)
        counts[group]=(slices[-1],v,w)
        if group[2]=='all':
            for n,col in enumerate(features):
                a=y[col].iloc[ix].dropna().astype(float)
                parts.append(dict(**key,feature=col,n_est=len(a),mean=a.mean(),median=a.median(),q10=a.quantile(.1),q90=a.quantile(.9)))
        c,l,h=interval(w)
        for j,col in enumerate(freq):
            risk.append(dict(**key,event=col,n_event=int(freq[col].sum()),fraction=c[j],lo=l[j],hi=h[j]))
    for name,a,b in contrast_map(labels):
        assert not np.intersect1d(labels[a],labels[b]).size
        p,q=counts[a],counts[b]
        key=dict(zip(label,a))
        key.update(n=len(labels[a]),category=name,ring_ref=b[1],activity_ref=b[3],n_ref=len(labels[b]))
        keys.append(key)
        slices.append(p[0]-q[0])
        # Absolute rates and direct risk differences. Ratios only if all comparators have events.
        c,l,h=interval(p[2]-q[2])
        r0=p[2];r1=q[2]
        ratio=np.divide(r0,r1,where=r1>0,out=np.full_like(r0,np.nan))
        d,e,f=interval(np.log(np.where(ratio>0,ratio,np.nan)))
        for j,col in enumerate(freq):
            risk.append(dict(**key,event=col,n_event=round(r0[0,j]*key['n']),ref_event=round(r1[0,j]*key['n_ref']),
                             fraction=r0[0,j],ref_fraction=r1[0,j],difference=c[j],lo=l[j],hi=h[j],
                             ratio=ratio[0,j],ratio_lo=np.exp(e[j]),ratio_hi=np.exp(f[j])))
    a=np.stack(slices)
    n=len(a)
    out=estimates(a.reshape(n*4,16,3))
    for i,k in enumerate(keys):
        g=tuple(k[t] for t in label)
        rep=counts[g][1]
        if k['category']!='group':
            ref=(k['panel'],k['ring_ref'],k['sensitivity'],k['activity_ref'])
            rep=rep-counts[ref][1]
        c,l,h=interval(rep)
        for r,region in enumerate(LAB_NAMES):
            for j,mark in enumerate(FORMAT):
                np.testing.assert_allclose(c[r,j],out['adult'][4*i+r,j],atol=.00002)
                all_rows.append(dict(**k,region=region,mark=mark,chr_lo=l[r,j],chr_hi=h[r,j],
                    **{k2:v[4*i+r,j] for k2,v in out.items()},**dict(zip(BIO.sample_id,a[i,r,:,j]))))
    for key,rows in [('contrasts',all_rows),('risks',risk),('profiles',parts)]:
        write(pd.DataFrame(rows),TAB/f'activity_{key}.tsv.gz',float_format='%.10g')
    return pd.DataFrame(all_rows)


def main():
    y=properties()
    ids,v,_,_=read_set()
    np.testing.assert_array_equal(y.center,ids.center)
    z=np.stack([v[:,0],v[:,1],v[:,2],v[:,0]-v[:,2]],axis=1)
    labels=dict(regions(y))
    print('groups',len(labels),flush=True)
    out=report(y,z,FEATURES,labels,{})
    w=out.query("panel=='ub' and region=='core' and mark=='total' and ring in ['gain','other','loss'] and "
                "sensitivity in ['all','raw_both','raw_H2A','no_chr6_8_9'] and category in ['group','activity'] and "
                "activity in ['any','control_ac','no_control_ac','young_ac','no_young_ac']")
    cols=['ring','sensitivity','activity','category','n','n_ref','P12_ctrl','age_ctrl','age_mut','P12','adult','adult_lo','adult_hi','chr_lo','chr_hi']
    print(w[cols].round(2).to_string(index=False))


if __name__=='__main__':main()
