# investigations/tet_reference/code/calibrate.py
"""Restrict raw comparisons to shared support across all 4 channels."""
from raw_profiles import *

def assign_group(x,chrom,regions):
    pos=x.pos.to_numpy()
    ans=[]
    for key,h in regions[regions.chrom==chrom].groupby('group'):
        used=np.zeros(len(pos),bool)
        for window,z in h.groupby('window'):
            mask=overlaps(pos,pos+1,z.start,z.end)&~used
            used|=mask
            y=x.loc[mask].copy()
            y['group']=key
            y['window']=window
            ans.append(y)
    return pd.concat(ans,ignore_index=True)

def annotate(run,label,q):
    x=pd.read_parquet(K/f'{label}.parquet')
    st=np.fromfile(K/f'{run}.strict','u1')
    d=calls(run)
    order=d.chr.argsort(kind='stable').to_numpy()
    assert np.array_equal(x[['chr','pos','strand','read']],d.iloc[order][['chr','pos','strand','read']])
    x['strict']=st[order]
    x=x[(x['first']==1)&x.wtopps.notna()&x.p7opps.notna()].copy()
    m='m' if label.endswith('Ox') else 's'
    x['wt']=x['wtopp'+m]
    x['p7']=x['p7opp'+m]
    x=x[['chr','pos','strict','y','p7','wt','wtopps','wtoppm','p7opps','p7oppm']]
    out=[]
    for k,g in x.groupby('chr'):
        chrom=f'chr{k}'
        with np.load(K/f'{chrom}.npz') as f:p=f['p']
        a=np.searchsorted(p,g.pos+101)-np.searchsorted(p,g.pos-100)
        out.append(assign_group(g.assign(cpd=np.digitize(a,[3,6,10])),chrom,q))
    return pd.concat(out,ignore_index=True).assign(channel=label)

def bins(a):
    return np.digitize(a,[.15,.5,.85])

def weights(z,method):
    # Match four raw channels on opposite-strand reference and sequence.
    if method=='density':code=z.cpd
    elif method=='p7':code=16*z.cpd+4*bins(z.p7opps)+bins(z.p7oppm)
    elif method=='wt':code=16*z.cpd+4*bins(z.wtopps)+bins(z.wtoppm)
    elif method=='none':code=np.zeros(len(z),int)
    else:raise ValueError(method)
    counts=np.bincount(4*code+z.ch,minlength=256).reshape(-1,4)
    support=(counts>0).all(1)
    norm=np.zeros(len(counts))
    norm[support]=4/(1/counts[support]).sum(1)
    return norm[code]/counts[code,z.ch.to_numpy()]

def evaluate(z,method):
    w=weights(z,method)
    lab=np.array(list(RUNS.values()))
    den=np.bincount(z.ch,weights=w,minlength=4)
    if den.min()<25:return {},{}
    if method!='none':assert np.allclose(den,den[0])
    result={}
    for adj in ['none','wt','p7']:
        y=z.y if adj=='none' else z.y-z[adj]
        # Chromosome sensitivity keeps the support weights fixed.
        numerator=np.bincount(4*(z.chr.astype(int)-1)+z.ch,weights=w*y,minlength=76).reshape(19,4)
        mass=np.bincount(4*(z.chr.astype(int)-1)+z.ch,weights=w,minlength=76).reshape(19,4)
        reps=np.vstack([np.ones(19),BOOT])
        if (reps@mass).min()<=0:continue
        rates=pd.DataFrame(100*(reps@numerator)/(reps@mass),columns=lab)
        m=rates.tkOx-rates.wtOx
        s=rates.tkBs-rates.wtBs
        result.update({(adj,'h'):s-m,(adj,'s'):s,(adj,'m'):m})
    n=dict(zip(lab,np.bincount(z.ch[w>0],minlength=4)))
    n['min_effective_n']=np.min(den**2/np.bincount(z.ch,weights=w*w,minlength=4))
    return result,n

def main():
    q=windows()
    keep=['pc_late','pc_late_distal','pc_early','pc_late_p7_0','pc_late_p7_2','pc_both_p7_2_distal','long_both','long_neither','DMV','gc_late_pc_late','pc_late_isolated']
    q=q[q.group.isin(keep)]
    z=pd.concat([annotate(k,v,q) for k,v in RUNS.items()],ignore_index=True)
    z['ch']=pd.Categorical(z.channel,categories=list(RUNS.values())).codes.astype(int)
    print('read observations',z.shape)
    rows=[]
    for key,tbl in z.groupby('group'):
        print(key,len(tbl),flush=True)
        for strict in [0,1]:
            for method in ['none','density','wt','p7']:
                data={k:evaluate(v,method) for k,v in tbl[tbl.strict>=strict].groupby('window')}
                if 'core' in data and 'flank' in data:
                    u,v=data['core'][0],data['flank'][0]
                    data['coreMinusFlank']=({i:u[i]-v[i] for i in u if i in v},{})
                for win,(rates,n) in data.items():
                    for (adj,mark),a in rates.items():
                        lo,hi=np.quantile(a[1:],[.025,.975])
                        rows.append(dict(group=key,window=win,strict=strict,match=method,adjust=adj,mark=mark,estimate=a.iloc[0],lo=lo,hi=hi,**n))
    d=pd.DataFrame(rows)
    write(d,O/'raw_support.tsv.gz')
    print(d.query("strict==1 and match=='p7' and adjust=='wt' and mark=='h'").round(2).to_string(index=False))

if __name__=='__main__':main()
