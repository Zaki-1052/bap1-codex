# investigations/tet_reference/code/direct_summary.py
"""Summarize regional direct chemistry differences on common positions or common strata."""
from direct import *
from spatial import BOOT
REPS=np.vstack([np.ones(19),BOOT])
GROUPS=[
    ('tails_strong_loss','tails_weak_loss'),('paired_strong_loss','paired_weak_loss'),
    ('pc_late','pc_early'),('pc_late_p7_0','pc_late_p7_2'),
    ('pc_late_p7_0_distal','pc_both_p7_2_distal'),
    ('pc_late','pc_both'),('frank_late','frank_early'),
    ('gc_late','gc_early'),('gc_late_pc_late','gc_late_pc_neither'),
    ('frank_early_pc_late','frank_late_pc_early'),
    ('gc_early_pc_late','gc_late_pc_early'),
    ('long_both','long_neither'),('long_both','shorter_both'),
    ('Brd','Etv'),('active_pc_h_high','active_pc_h_low'),
    ('active_ba_h_high','active_ba_h_low')]

def row_div(num,den):
    return np.divide(num,den,out=np.full_like(num,np.nan,dtype='f8'),where=den>0)

def differences(data):
    # columns interleave oxBS (m) and BS (s).
    z=data.reshape(len(data),-1,2)*100
    if z.shape[1]==3:
        contrasts={'vs_WT1':z[:,0]-z[:,1],'vs_WT2':z[:,0]-z[:,2],'vs_mean':z[:,0]-z[:,1:].mean(1),'WT2_WT1':z[:,2]-z[:,1]}
    else:contrasts={'vs_comparator':z[:,0]-z[:,1]}
    result={}
    for tag,x in contrasts.items():
        for name,value in [('m',x[:,0]),('s',x[:,1]),('h',x[:,1]-x[:,0])]:
            result[tag,name]=value
    return result

def strict(rows):
    cols=LABELS if rows.support.iat[0] in ['strand6','dyad6'] else ['tkOx','tkBs','refOx','refBs']
    x=rows.set_index('chrom').reindex(AUTO,fill_value=0)
    den=REPS@x.n.to_numpy()
    if den[0]<1:return None,{}
    values=differences(row_div(REPS@x[cols].to_numpy(),den[:,None]))
    comps='vs_mean' if len(cols)==6 else 'vs_comparator'
    for metric in ['projected','one_each','conflict']:
        ctrl=(x['wt1_'+metric]+x['wt2_'+metric])/2 if len(cols)==6 else x['comparator_'+metric]
        values[comps,metric]=100*row_div(REPS@(x['tk_'+metric]-ctrl).to_numpy(),den)
    return values,dict(n=int(den[0]),blocks=(x.n>0).sum())

def binned(rows):
    d=rows.set_index(['chrom','stratum']).reindex(pd.MultiIndex.from_product([AUTO,range(64)]),fill_value=0)
    n,c,p=[d[[k+'_'+t for k in LABELS]].to_numpy().reshape(19,64,6) for t in ['n','c','p']]
    for match in ['none','density','p7']:
        q={'none':1,'density':4,'p7':64}[match]
        N=n.reshape(19,q,-1,6).sum(2)
        tot=N.sum(0)
        active=(tot>0).all(1)
        if not active.any():continue
        w=np.zeros_like(tot,dtype='f8')
        w[active]=1/tot[active]
        w[active]/=w[active].sum(1,keepdims=True)
        mass=(tot*w).sum(0)
        assert np.allclose(mass,mass[0])
        eff=mass**2/(tot*w**2).sum(0)
        den=REPS@(N*w).sum(1)
        support=dict(zip(LABELS,tot[active].sum(0).astype(int)))
        support.update(n=int(eff.min()),blocks=((N*w).sum(1)>0).all(1).sum(),retained_bins=active.sum())
        for adjustment in ['none','p7']:
            num=c if adjustment=='none' else c-p
            val=REPS@(num.reshape(19,q,-1,6).sum(2)*w).sum(1)
            yield match+'_'+adjustment,differences(row_div(val,den)),support

def add_rows(base,meta,values,out):
    for (contrast,mark),vals in values.items():
        good=np.isfinite(vals[1:])
        if good.sum()==len(BOOT) and meta['n']>=50 and meta['blocks']>=10:
            lo,hi=np.quantile(vals[1:],[.025,.975])
        else:lo=hi=np.nan
        out.append(dict(**base,**meta,contrast=contrast,mark=mark,value=vals[0],lo=lo,hi=hi))

def by_method(mode,kind,method,sets):
    selected=set(sum([list(z) for z in GROUPS],[]))
    out=[]
    def emit(group,window,diff,vals,meta):
        add_rows(dict(mode=mode,kind=kind,support=method,group=group,window=window,subtract=diff),meta,vals,out)
    def diff_values(a,b):
        left,i=a;right,j=b
        return ({k:left[k]-right[k] for k in left},dict(n=min(i['n'],j['n']),blocks=min(i['blocks'],j['blocks'])))
    for group,windows in sets.items():
        if 'core' in windows and 'flank' in windows:
            windows['coreMinusFlank']=diff_values(windows['core'],windows['flank'])
        for window,(vals,meta) in windows.items():emit(group,window,'none',vals,meta)
    for g1,g0 in GROUPS:
        if g1 not in sets or g0 not in sets:continue
        for win in set(sets[g1])&set(sets[g0]):
            vals,meta=diff_values(sets[g1][win],sets[g0][win])
            emit(g1,win,g0,vals,meta)
    return out

def main(suffix):
    pos=read(O/f'direct_position_sums{suffix}.tsv.gz')
    bins=pd.read_parquet(O/f'direct_bins{suffix}.parquet')
    out=[]
    for (mode,support),a in pos.groupby(['mode','support']):
        sets={}
        for (group,win),q in a.groupby(['group','window']):
            vals,meta=strict(q)
            if vals is not None:sets.setdefault(group,{})[win]=(vals,meta)
        out.extend(by_method(mode,'position',support,sets))
        del sets
    for mode,data in bins.groupby('mode'):
        print('profiles',mode,flush=True)
        sets={}
        for (group,win),q in data.groupby(['group','window']):
            for key,vals,meta in binned(q):
                sets.setdefault(key,{}).setdefault(group,{})[win]=(vals,meta)
        for method,s in sets.items():out.extend(by_method(mode,'stratum',method,s))
        del sets
    d=pd.DataFrame(out).sort_values(['mode','kind','support','group','subtract','window','contrast','mark'])
    write(d,O/f'direct_contrasts{suffix}.tsv.gz')
    print(d.query("group in ['pc_late','long_both'] and mode=='r1' and subtract=='none' and mark=='h' and contrast in ['vs_mean','vs_comparator']").iloc[:,:13].round(3).to_string(index=False))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--suffix',default='')
    main(ap.parse_args().suffix)
