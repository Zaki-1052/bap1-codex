# investigations/gene_contacts/code/chemistry_sites.py
"""Match EM and pilot WGBS counts to the earlier 5 kb high and low tails on the same CpGs."""
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np
import pandas as pd

from inputs import ROOT,TARGET,WORK,read,save,note,TRACK,AUTOS
sys.path.insert(0,str(ROOT/'verification'))
import check as old

PILOT=['ctrl_3139','ctrl_3200','mut_3391','mut_3201']
EM=[g+'_'+p for g in ['ctrl','mut'] for p in ['F1','F2','M1','M2']]
ADULT=['T'+str(j) for j in range(8,16)]
DIRECTION=ROOT/'investigations/direction/results'
COORD=['chrom','start','gene']

def packet():
    lib=read(ROOT/'investigations/acquisition/results/libraries.tsv')
    assert lib.offset.tolist()==list(range(16))
    cross=read(ROOT/'investigations/cohorts/results/deep_EM_evoC.tsv')
    assert cross.loc[cross.pilot.notna()].set_index('pilot').loc[PILOT,'em_sample'].tolist()==[EM[j] for j in (2,3,6,7)]
    assert cross.loc[cross.sex=='F','pilot'].isna().all()
    panel,ev,em=old.archives(lib)
    for p in sorted(old.CHECKED):
        note(p)
    # Check the percentage, depth and link of every archive entry in both orders.
    with ZipFile(ROOT/'investigations/em_strands/input/cg_strands.zip') as f:
        for j,k in enumerate(EM,8):
            u=np.frombuffer(f.read(k+'.bin'),dtype=[('depth','<u4'),('f','<u2')]).reshape(-1,2)
            n=u['depth'].astype('i8')
            m=np.rint(n*u['f']/10000.).astype('i8')
            np.testing.assert_allclose(100*m/np.where(n>0,n,np.nan),em[j],atol=1e-9)
            for idx,strand in enumerate(['p','m']):
                panel[f'{k}_{strand}_mod']=m[:,idx]
                panel[f'{k}_{strand}_n']=n[:,idx]
    fixed=['chrom','pos0','tail','background']+[v for v in panel if v.endswith(('_n','_mod'))]
    small=panel[fixed].rename(columns={'pos0':'pos'})
    assert not small.duplicated(['chrom','pos']).any() and len(fixed)==36
    return small

def ranks():
    s=read(TARGET/'scale_weights.parquet')
    t=read(TARGET/'grid.parquet')
    genes=read(TARGET/'scale_genes.parquet').query("local=='ac20' and mass=='equal'").set_index('gene')
    q=s[s.reference=='ac20'][COORD].merge(t[COORD+['n',*ADULT]],on=COORD,how='left',validate='one_to_one')
    for key in ['ac20','P21ratio']:
        w=s[s.reference==key].reset_index(drop=True)
        assert q[COORD].equals(w[COORD])
        q[key+'_q']=genes.loc[q.gene,key+'_q'].to_numpy()
        q[key+'_tail']=np.sign(w.within).astype(int)
        assert (w.between.gt(0)==q[key+'_q'].eq(5)).all()
    assert len(q)==62567 and q.gene.nunique()==2922
    return q[q.ac20_tail.ne(0)|q.P21ratio_tail.ne(0)]

def build():
    panel=packet()
    s=ranks()
    k=read(TARGET/'sources.tsv').set_index('file')
    order=read(DIRECTION/'files_pilot.tsv').set_index('sample').loc[PILOT]
    seq=read(ROOT/'investigations/sequence/results/grid.tsv').set_index('chrom')
    files=[]
    for label,meta in order.iterrows():
        path=note(WORK/'retained/direction'/(label+'.npz'))
        assert meta.sha256==TRACK[-1][-1]
        files.append(np.load(path))
    site_list=[]
    audit=[]
    for chrom in AUTOS:
        raw=read(WORK/'retained/discordance/genic'/f'{chrom}.parquet')
        assert TRACK[-1][-1]==k.at[TRACK[-1][1],'sha256']
        raw=raw[['pos','gene',*ADULT]].copy()
        raw['start']=raw.pos//5000*5000
        selected=s[s.chrom==chrom].sort_values('start')
        # Check that the exact underlying positions sum back to the 5 kb observations.
        y=raw.merge(selected.drop(columns=ADULT),on=['start','gene'],validate='many_to_one').sort_values('pos')
        assert y.pos.is_unique
        group=y.groupby('start')
        np.testing.assert_array_equal(group.size(),selected.n)
        np.testing.assert_allclose(group[ADULT].mean(),selected[ADULT],atol=1e-6)
        h=note(WORK/'retained/sequence'/f'{chrom}.npz')
        assert TRACK[-1][-1]==seq.at[chrom,'sha256']
        with np.load(h) as pack:
            pos=pack['pos']
        i=np.searchsorted(pos,y.pos)
        np.testing.assert_array_equal(pos[i],y.pos)
        wg=np.stack([f[chrom][i] for f in files],axis=1)
        assert np.all(wg[...,0]<=wg[...,1]) and wg.min()>=0
        with np.load(note(WORK/'retained/wgbs'/f'{chrom}.npz')) as original:
            idx=np.searchsorted(original['pos'],y.pos)
            np.testing.assert_array_equal(original['pos'][idx],y.pos)
            obs=original['counts'][idx][:,[list(original['samples']).index(k) for k in PILOT]].astype('i8')
            obs[:,:,1]+=obs[:,:,0]
            np.testing.assert_array_equal(wg.sum(axis=2),obs)
        have=(wg[...,1].max(2)>0)
        paired=have[:,:2].any(1)&have[:,2:].any(1)
        onpanel=panel[panel.chrom==chrom]
        incl=y.pos.isin(onpanel.pos).to_numpy()
        z=y[paired|incl].copy()
        for j,label in enumerate(PILOT):
            for a,strand in enumerate(['p','m']):
                z['W_'+label+'_'+strand+'_mod']=wg[paired|incl,j,a,0]
                z['W_'+label+'_'+strand+'_n']=wg[paired|incl,j,a,1]
        z=z.drop(columns='n').merge(onpanel,how='left',on=['chrom','pos'],validate='one_to_one')
        z['pilot']=paired[paired|incl]
        z['EM']=incl[paired|incl]
        assert np.array_equal(z.EM,z.background.notna())
        for col in ['background','tail']:
            z[col]=z[col].eq(True)
        assert np.array_equal(z.EM,z.background|z['tail'])
        audit.append([chrom,len(y),len(z),int(z.pilot.sum()),int(z.EM.sum()),int(z.background.sum()),int(z['tail'].sum())])
        site_list.append(z)
        print(*audit[-1],flush=True)
    for f in files:
        f.close()
    p=pd.concat(site_list,ignore_index=True)
    save(p,'chemistry_sites.parquet')
    save(pd.DataFrame(audit,columns=['chrom','shared_evoC','retained','WGBS','EM','random','developmental']),'chemistry_coverage.tsv')
    save(pd.DataFrame(TRACK,columns=['root','path','bytes','sha256']),'chemistry_sources.tsv')
    print('Sites',pd.DataFrame(audit).iloc[:,1:].sum().tolist(),'genes',p.gene.nunique())

if __name__=='__main__':
    build()
