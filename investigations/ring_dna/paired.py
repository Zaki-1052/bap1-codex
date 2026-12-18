# investigations/ring_dna/paired.py
"""At reciprocal peak pairs, does the modification deficit track the shifted RING1B summit?"""
from cross import estimates,chromosome_means
from features import *
from scipy.stats import t as student

METRICS=['core_adult_ring_c','core_adult_ub_c','core_adult_ac_c','core_adult_me3_c','core_adult_atac_c',
         'core_adult_ring_d','core_adult_ub_d','core_adult_ac_d','core_adult_me3_d','core_adult_atac_d',
         'core_adult_k36me2_d','core_adult_z_d','q30_core_primary_d','unique_core_primary_d',
         'q30_core_earlier_batch_d','unique_core_earlier_batch_d','core_P12_ac_c','core_P12_ub_c','core_P12_me3_c',
         'visible_200','logN','core_adult_gst_d']


def pairs(x):
    key=['ub_source_row','ring_source_row','chrom']
    fields=key+['center','direction','ctrl_ac','ctrl_me3','N_core','young_ac']
    a=x[x.panel.eq('ub')&x.ring_direction.ne('none')][fields].reset_index()
    b=x[x.panel.eq('ring')&x.ub_direction.ne('none')][fields].reset_index()
    # A pair whose summits lie in each other's full peaks identifies one unique counterpart.
    m=a.merge(b,on=key,how='inner',validate='1:1',suffixes=('_u','_r'))
    assert m.index_r.is_unique and m.index_u.is_unique
    p=m.index_r.to_numpy()
    q=m.index_u.to_numpy()
    np.testing.assert_array_equal(m.center_r,x.ring_center.iloc[q])
    np.testing.assert_array_equal(m.center_u,x.ub_center.iloc[p])
    np.testing.assert_array_equal(m.direction_r,x.ring_direction.iloc[q])
    np.testing.assert_array_equal(m.direction_u,x.ub_direction.iloc[p])
    m['distance']=(m.center_r-m.center_u).abs()
    m['nonoverlap']=m.distance.ge(401)
    m['support']=m.N_core_r.ge(3)&m.N_core_u.ge(3)
    m['raw_both']=np.all(
        [(x[f'{method}_near_primary_strict'].to_numpy()[p]==1)&
         (x[f'{method}_near_earlier_batch_d'].to_numpy()[p]>0)
             for method in ['q30','unique']],axis=0)
    for k in METRICS:
        m[k+'_gap']=x[k].to_numpy()[p]-x[k].to_numpy()[q]
    return m


def groups(x):
    both=x.direction_u.eq('gain')
    for r in ['gain','other','loss']:
        for key,active in [
            ('any',x.chrom.notna()),('no_ctrl_ac',~x.ctrl_ac_u),('ctrl_ac',x.ctrl_ac_u),
            ('either_active',x.ctrl_ac_u|x.ctrl_ac_r),('neither_active',~x.ctrl_ac_u&~x.ctrl_ac_r),
            ('no_6_8_9',~x.chrom.isin(['chr6','chr8','chr9'])),('consistent',x.ctrl_ac_u==x.ctrl_ac_r),
            ('raw_gain',x.raw_both),('dense',x.support),('proximal',x.distance.lt(1000))]:
            if key=='raw_gain' and r!='gain':continue
            idx=x.nonoverlap&active&both&x.direction_r.eq(r)
            if idx.sum()>=10:yield r,key,np.flatnonzero(idx)
        for j,(low,high) in enumerate([(1,100),(101,200),(201,400),(401,600),(601,1000),(1001,200000)]):
            idx=both&x.direction_r.eq(r)&x.distance.between(low,high)
            if idx.sum()>=10:yield r,'distance'+str(j),np.flatnonzero(idx)
    for q in ['loss','other']:
        for r in ['gain','other','loss']:
            idx=x.nonoverlap&x.direction_u.eq(q)&x.direction_r.eq(r)
            if idx.sum()>=10:yield r,'U_'+q,np.flatnonzero(idx)


def run():
    x=properties()
    x['logN']=np.log1p(x.N_core)
    m=pairs(x)
    f,d,_,_=read_set()
    np.testing.assert_array_equal(x.center,f.center)
    v=d[m.index_r.to_numpy(),0]
    u=d[m.index_u.to_numpy(),0]
    gap=v-u
    for k,arr in [('R',v),('U',u),('gap',gap)]:
        for j,mark in enumerate(FORMAT):
            avg=arr[:,:,j].reshape(len(arr),4,4).mean(2)
            base=k+'_'+mark+'_'
            for i,group in enumerate(SAMPLES):m[base+group]=avg[:,i]
            for d1,code in zip([(4,0),(12,8)],['P12','adult']):
                n,l=d1
                m[base+code]=avg[:,n//4]-avg[:,l//4]
                for b in [0,1]:
                    m[base+code+'_B'+str(b+1)]=(arr[:,n+b:n+4:2,j]-arr[:,l+b:l+4:2,j]).mean(1)
    write(m,TAB/'reciprocal_peaks.tsv.gz',float_format='%.9g')
    cls={};context=[];diags=[];jack={}
    for r,key,subset in groups(m):
        t=m.iloc[subset]
        h=dict(ring=r,label=key,n=len(t),chromosomes=t.chrom.nunique(),median_distance=t.distance.median())
        for name,values in [('R',v),('U',u),('gap',gap)]:
            val=values[subset]
            cls[r,key,name]=(h,val.mean(0))
            nr=[]
            for c in AUTO:
                hit=val[t.chrom.ne(c)]
                nr.append(hit.mean(0) if len(hit) else np.full_like(val[0],np.nan))
            jack[r,key,name]=np.stack(nr)
        for field in METRICS:
            a=t[field+'_gap'].to_numpy()
            lo,hi=chromosome_means(t.chrom,a[:,None])
            context.append(dict(**h,mark=field,mean=a.mean(),median=np.median(a),pos=(a>0).sum(),neg=(a<0).sum(),lo=lo[0],hi=hi[0]))
        for mark in FORMAT:
            change=t['gap_'+mark+'_adult']
            s=t['gap_'+mark+'_adult_B1']
            z=t['gap_'+mark+'_adult_B2']
            diags.append(dict(**h,mark=mark,median=change.median(),below=(change< -1.e-5).sum(),above=(change>1.e-5).sum(),
                  below_both=((s< -1.e-5)&(z< -1.e-5)).sum(),above_both=((s>1.e-5)&(z>1.e-5)).sum()))
    # Compare the two internal differences within each biological library, not as independent estimates.
    for r,k,w in list(cls):
        if r=='gain' and ('other',k,w) in cls:
            a,ma=cls[r,k,w];b,mb=cls['other',k,w]
            cls['contrast',k,w]=({**a,'ring':'gain_minus_other','n_ref':b['n']},ma-mb)
            jack['contrast',k,w]=jack[r,k,w]-jack['other',k,w]
    labels=list(cls)
    stats=estimates(np.stack([q[1] for q in cls.values()]))
    rows=[]
    for i,k in enumerate(labels):
        h,values=cls[k]
        jk=jack[k][:,12:].mean(1)-jack[k][:,8:12].mean(1)
        width=student.ppf(.975,18)*np.sqrt((18/19)*np.sum((jk-jk.mean(0))**2,axis=0))
        for j,mark in enumerate(FORMAT):
            rows.append(dict(**h,center=k[2],mark=mark,adult_chr_lo=stats['adult'][i,j]-width[j],
                      adult_chr_hi=stats['adult'][i,j]+width[j],**{field:y[i,j] for field,y in stats.items()},
                      **dict(zip(BIO.sample_id,values[:,j]))))
    for name,q in [('effects',rows),('profiles',context),('signs',diags)]:
        write(pd.DataFrame(q),TAB/f'paired_{name}.tsv.gz',float_format='%.10g')
    print(pd.DataFrame(rows).query("mark=='total' and label in ['any','ctrl_ac','no_ctrl_ac','dense','raw_gain'] and "
          "(center=='gap' or label=='any')")[['ring','label','center','n','P12_ctrl','P12_mut','adult_ctrl','adult_mut',
             'P12','adult','adult_lo','adult_hi','adult_chr_lo','adult_chr_hi','age_interaction']].round(3).to_string(index=False))


if __name__=='__main__':run()
