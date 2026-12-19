# investigations/tet_reference/code/rescan_summary.py
"""How much can the TKO Q20 rule and early read block change outputs?"""
from technical import *
from spike import definitions as controls

def block_qc():
    summary=[]
    for run in ORDER[:2]:
        events=read(O/f'{run}_q20.tsv.gz')
        pivot=events.query('paired').groupby(['block','mate','allele'])[['size','sum']].sum().unstack('allele')
        out=pd.DataFrame(dict(n=pivot['size'].sum(axis=1),n20=pivot['sum'].sum(axis=1),
            retainC=pivot['sum'][1]/pivot['size'][1],retainT=pivot['sum'][0]/pivot['size'][0],
            all=pivot['size'][1]/pivot['size'].sum(axis=1),q20=pivot['sum'][1]/pivot['sum'].sum(axis=1)))
        out['shift_pp']=100*(out.q20-out['all'])
        out['run']=run
        summary.append(out.reset_index())
    a=pd.concat(summary)
    write(a,O/'q20_blocks.tsv')
    print(a.query("mate==1").round(3).to_string(index=False))
    df=pd.concat([read(O/f'{run}_spike_blocks.tsv.gz') for run in ORDER[:2]])
    x=df.groupby(['run','block','state'])[['n','C','n_high','C_high']].sum().reset_index()
    x['p']=x.C/x.n;x['p20']=x.C_high/x.n_high
    write(x,O/'block_controls.tsv')

def setup():
    genes,e=definitions()
    return genes[genes.group.isin(['long_both','long_neither','shorter_both','Hox'])],e[e.group.isin(['pc_late','pc_early','pc_both','pc_late_p7_0','gc_late_pc_late','frank_late','atac_loss'])]

def per_chrom(chrom,genes,e):
    p,x,ev=get_grid(chrom)
    common=np.isfinite(x[:,:,:,0]).all(2).any(1)&(ev[:,:,0]>=0).all(1)
    p=p[common];ev=ev[common]
    pub=x[common]
    ss=np.isfinite(pub[:,:,:,0]).all(2)
    old=np.where(ss[:,:,None,None],pub,0).sum(axis=1)/ss.sum(1)[:,None,None]
    del x
    # Restrict to exactly the same observed strands for each dyad when
    # comparing quality filters under a common strand support.
    z={}
    required=['q20','all','late','late_q20']
    for j,run in enumerate(ORDER):
        with np.load(K/'full'/run/f'{chrom}.npz') as a:
            for m in ['r1','r2']:
                z[j,'q20',m]=a[m].reshape(-1,2,2)[common]
        if j<2:
            with np.load(K/'unfiltered'/run/f'{chrom}.npz') as a:
                for key in required[1:]:
                    for m in ['r1','r2']:
                        z[j,key,m]=a[m+'_'+key].reshape(-1,2,2)[common]
    g=genes[genes.chrom==chrom]
    h=e[e.chrom==chrom]
    records=[]
    for mode in ['r1','r2','r1_or_r2']:
        raw={}
        for key in required:
            mat=[]
            for j in range(6):
                v=key if j<2 else 'q20'
                if mode=='r1_or_r2':
                    a=z[j,v,'r1']
                    b=z[j,v,'r2']
                    c=np.where(a.any(2,keepdims=True),a,b)
                else:c=z[j,v,mode]
                mat.append(c.sum(1,dtype='i4'))
            raw[key]=np.stack(mat,axis=1)
        for support in ['six','pooled']:
            counts=raw if support=='six' else {k:np.concatenate([a[:,:2],a[:,2:4]+a[:,4:6]],axis=1) for k,a in raw.items()}
            valid={k:(a.sum(2)>0).all(1) for k,a in counts.items()}
            # A positive Q20 dyad always has a no-threshold observation.
            assert (valid['all']|~valid['q20']).all()
            for search in ['fixed','retained','all','late','late_q20']:
                sel=valid['q20'].copy() if search in ['fixed','retained'] else valid[search]
                if search=='fixed':sel &= valid['late']&valid['late_q20']
                if not sel.any():continue
                values=dict(pub_h=old[sel,3,1]-old[sel,2,1],ba_h=(ev[sel,12:,1].mean(1)-ev[sel,8:12,1].mean(1))/1000)
                keys=required if search=='fixed' else ['q20','all'] if search=='retained' else [search]
                for k in keys:
                    obs=counts[k][sel]
                    rates=obs[:,:,1]/obs.sum(2)
                    for tag,a in [('m',rates[:,::2]),('s',rates[:,1::2]),('h',rates[:,1::2]-rates[:,::2])]:
                        values[k+'_'+tag]=a[:,0]-a[:,1:].mean(1)
                        values[k+'_tk_'+tag]=a[:,0]
                    values[k+'_clip']=np.maximum(rates[:,1]-rates[:,0],0)-np.maximum(rates[:,3::2]-rates[:,2::2],0).mean(1)
                if search in ['fixed','retained']:values['all_minus_q20']=values['all_h']-values['q20_h']
                if search=='fixed':
                    values['late_minus_q20']=values['late_h']-values['q20_h']
                    values['late_q20_minus_late']=values['late_q20_h']-values['late_h']
                d=aggregate_ranges(p[sel],values,g,h)
                records.append(d.assign(chrom=chrom,mode=mode,support=support,selection=search))
    print(chrom,len(records),flush=True)
    return pd.concat(records,ignore_index=True)

def final(d):
    keys=['mode','support','selection','weight','group']
    out=[]
    for group,x in d.groupby(keys):
        windows={}
        for name,z in x.groupby('window'):
            z=z.set_index('chrom').reindex(AUTO)
            den=z.n if group[-2]=='site' else z.elements
            draw=np.vstack([np.ones(19),BOOT])
            cols=z.drop(columns=keys+['elements','window','n']).dropna(axis=1,how='all')
            den0=draw@den.fillna(0).to_numpy()
            av=100*(draw@cols.fillna(0).to_numpy())/np.where(den0>0,den0,np.nan)[:,None]
            windows[name]=(pd.DataFrame(av,columns=cols.columns),z.n.sum(),z.elements.sum(),(den>0).sum())
        if 'core' in windows and 'flank' in windows:
            u,v=windows['core'],windows['flank']
            assert u[2]==v[2]
            windows['spatial']=(u[0]-v[0],min(u[1],v[1]),u[2],u[3])
        for win,(a,n,regions,blocks) in windows.items():
            if regions<15:continue
            rng=a.iloc[1:].quantile([.025,.975])
            for name in a:
                out.append(dict(**dict(zip(keys,group)),window=win,n=n,regions=regions,blocks=blocks,signal=name,estimate=a.at[0,name],lo=rng.at[.025,name] if blocks>=10 else np.nan,hi=rng.at[.975,name] if blocks>=10 else np.nan))
    return pd.DataFrame(out)

if __name__=='__main__':
    block_qc()
    g,e=setup()
    d=pd.concat([per_chrom(chrom,g,e) for chrom in AUTO])
    write(d,O/'quality_support_by_chrom.tsv.gz')
    r=final(d)
    write(r,O/'quality_support.tsv.gz')
    print(r.query("mode=='r1_or_r2' and weight=='region' and selection=='fixed' and group in ['long_both','pc_late','pc_early'] and signal in ['q20_h','all_h','late_h','late_q20_h','pub_h','ba_h']").pivot(index=['support','group','window','regions'],columns='signal',values='estimate').round(2).to_string())
