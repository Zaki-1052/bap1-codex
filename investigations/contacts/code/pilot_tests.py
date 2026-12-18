# investigations/contacts/code/pilot_tests.py
"""Test consequences of the 25 kb comparison using independent measurement chemistry."""
from common import *
from axes import cohort,grid,K3
from orthogonal import PAIRLIST,MASKS
from scipy.stats import spearmanr

def build():
    d=cohort()
    z=grid(d)
    z['kq']=pd.qcut(d[K3],5,labels=False)+1
    pilot=pd.read_parquet(CACHE/'pilot25.parquet',use_threads=False)
    z=z.merge(pilot,on=['chrom','start'],validate='one_to_one',how='left')
    assert len(z)==len(d) and z.wgc_n_pool.notna().all()
    return z

def contrasts(z):
    q=z.uq; p=z.pq; k=z.kq
    top=(q==5); low=(q==1); up=(p==5); dn=(p==1)
    both=z.both&z.flip
    return {'U':(top,low),'P':(up,dn),'K':(k==5,k==1),
      'U_given_P1':(top&dn,low&dn),'U_given_P5':(top&up,low&up),
      'P_given_U1':(low&up,low&dn),'P_given_U5':(top&up,top&dn),
      'marked_H_vs_rest':(both&z.held,both&~z.held),
      'unmarked_H_vs_rest':(z.never&z.flip&z.held,z.never&z.flip&~z.held),
      'marked_H_vs_rest_strict':(both&z.held&z.ncg.ge(100),both&~z.held&z.ncg.ge(100))}

def backgrounds(z):
    return {'all':np.ones(len(z),bool),'U1_P1':z.uq.eq(1)&z.pq.eq(1),
        'U1_P5':z.uq.eq(1)&z.pq.eq(5),'U5_P1':z.uq.eq(5)&z.pq.eq(1),'U5_P5':z.uq.eq(5)&z.pq.eq(5),
        'marked_H':z.both&z.flip&z.held,'marked_rest':z.both&z.flip&~z.held}

def pilot_populations(z):
    comparisons=contrasts(z); groups=backgrounds(z)
    chrom=z.chrom.str[3:].astype(int).to_numpy()-1
    effects=[]
    bygroup=[]
    for sample in [p[2] for p in PAIRLIST]+['pool','common']:
        if sample in ['pool','common']: params=['wgc','evc']
        else: params=['wgc','evc']+[f'{method}_{k}' for method in ['emseq','wgbs'] for k in MASKS]
        for assay in params:
            depth='wgc' if assay=='evc' else assay
            y=z[assay+'_delta_'+sample].to_numpy()
            n=z[depth+'_n_'+sample].to_numpy()
            assert np.array_equal(np.isfinite(y),n>0)
            for mn in ([1,5] if sample!='common' else [1]):
                good=n>=mn
                for contrast,(q,r) in comparisons.items():
                    indices=[np.asarray(q)&good,np.asarray(r)&good]
                    w=[]
                    for ix in indices:
                        assert ix.sum()>0
                        w.append([ix.sum(),n[ix].sum(),y[ix].mean(),np.average(y[ix],weights=n[ix])])
                    effects.append([contrast,mn,sample,assay,*w[0],*w[1],w[0][2]-w[1][2],w[0][3]-w[1][3]])
                if mn!=1: continue
                for group,take in groups.items():
                    idx=np.asarray(take)&good
                    bygroup.append([group,sample,assay,idx.sum(),n[idx].sum(),y[idx].mean(),np.average(y[idx],weights=n[idx])])
    test=pd.DataFrame(effects,columns=['contrast','min_shared','sample','assay','n_bins1','n_sites1','mean1','weighted1',
                                      'n_bins2','n_sites2','mean2','weighted2','delta','weighted_delta'])
    levels=pd.DataFrame(bygroup,columns=['group','sample','assay','n_bins','n_sites','mean','weighted'])
    tsv(test,'pilot_contrasts.tsv');tsv(levels,'pilot_groups.tsv')
    print(test[(test.min_shared==1)&test.assay.eq('wgc')&
                test.contrast.isin(['U','P','K','marked_H_vs_rest'])].round(4).to_string(index=False))
    core=test[(test.min_shared==1)&~test['sample'].isin(['pool','common'])]
    print('Averages over four pairs. These share animals.')
    print(core.pivot_table(index='contrast',columns='assay',values='delta',aggfunc='mean').round(4).to_string())
    print('Base case pooled')
    print(levels[levels['sample']=='pool'].round(4).to_string(index=False))

def compact(z):
    d=z[['chrom','start','end','uq','pq','kq','both','flip','held','ncg','U','PC','k36me2','total','hmc','fraction',
          'wgc_delta_pool','wgc_n_pool','evc_delta_pool','wgc_delta_common','wgc_n_common','evc_delta_common']].copy()
    for method in ['wgbs','emseq']:
        for assay in MASKS:
            cols=[f'{method}_{assay}_delta_'+p[2] for p in PAIRLIST]
            d[method+'_'+assay]=z[cols].mean(axis=1,skipna=False)
    d.to_parquet(CACHE/'pilot_tests.parquet',index=False)
    tsv(d[d.both&d.flip],'pilot_marked_AB.tsv.gz')
    y=d.groupby(['uq','pq']).agg(n=('total','size'),
        n_wgbs=('wgc_delta_pool','count'),n_cpg=('wgc_n_pool','sum'),wgbs=('wgc_delta_pool','mean'),
        common=('wgc_delta_common','mean'),evoc=('evc_delta_pool','mean'),
        emseq_ca=('emseq_CA','mean'),emseq_cac=('emseq_CAC','mean'),emseq_cc=('emseq_CC','mean'),
        wgbs_ca=('wgbs_CA','mean'),wgbs_cac=('wgbs_CAC','mean'),wgbs_cc=('wgbs_CC','mean')).reset_index()
    tsv(y,'pilot_grid.tsv')
    print(y.round(3).to_string(index=False))

if __name__=='__main__':
    info()
    z=build()
    pilot_populations(z)
    compact(z)
