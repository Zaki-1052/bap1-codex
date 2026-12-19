# investigations/cerebellar_dnmt/measure.py
"""Compute dyad means, direct strand differences and diagnostics of imputed contrasts."""
from study import *
from collections import defaultdict
from itertools import product

PAIRS=list(product(range(2),range(2,4)))
PAIRED=['paired','unit_pair']
REFERENCE=['He','He_single','WT8ref']
SHARED=['same_strand','same_window']
COUNTS=['dyads','windows','plus','minus','both','m','n','unit','pair_unit']
COLS=['T','by_window','placed_T','reference_gap','gap','imbalance']
CLASSES=['aligned','opposed']
RESTRICTED=['count','high_n','low_n','high_mod','low_mod','high_gt','low_gt','tie',
            'high_rate_sum','low_rate_sum','gap_sum','reference_gap_sum','imbalance_sum']
P=len(COEFS)
K=len(COUNTS)
L=len(COLS)


def matrix(d,delta):
    return np.column_stack([np.ones(len(d['pos'])),delta[d['code']],delta[d['near']][:,[0,2]]])


def window_average(pos,values):
    win=pos//500
    assert (np.diff(win)>=0).all()
    starts=np.flatnonzero(np.r_[True,np.diff(win)!=0]) if len(win) else np.empty(0,int)
    return starts,np.add.reduceat(values,starts)/np.diff(np.r_[starts,len(values)])


def units(mode,sample,selection,d,z,depth,x,ref=None,mods=None):
    """Extract only observed positions. Negative values are possible in same-strand contrasts."""
    idx=np.flatnonzero(selection)
    n=depth[idx]
    present=n>0
    plus,minus=present.T
    assert (plus|minus).all()
    both=plus&minus
    measured=np.where(present,z[idx],0.)
    if ref is None:
        baseline=np.zeros(len(idx))
        ref_gap=np.zeros(len(idx))
        placed=np.zeros(len(idx))
    else:
        q=ref[idx]
        assert np.isfinite(q).all()
        baseline=q.mean(1)
        ref_gap=q[:,0]-q[:,1]
        placed=np.where(present,q,0.).sum(1)/(1+both)
    obs=measured.sum(1)/(1+both)
    bias=plus.astype(int)-minus.astype(int)
    gap=2*(measured[:,0]-measured[:,1]-bias*baseline)/(1+both)
    if mode=='observed':
        # Only means enter for this mode. No arbitrary single-strand gap reported.
        gap[:]=0.
    else:
        np.testing.assert_allclose(gap[both],measured[both,0]-measured[both,1],atol=1.e-10)
    y=np.column_stack([obs,np.zeros_like(obs),placed,ref_gap,gap,bias])
    assert np.isfinite(y).all()
    raw_m=mods[idx].sum(axis=1) if mods is not None else np.zeros(len(idx))
    counts=np.column_stack([np.ones(len(idx)),np.zeros(len(idx)),plus,minus,both,raw_m,n.sum(axis=1),
                            n.sum(axis=1)==1,(n==1).all(axis=1)])
    return mode,sample,dict(pos=d['pos'][idx],tags=d['tags'][idx],x=x[idx],y=y,n=present,counts=counts,
                            measured=measured)


def selections(d,x):
    n=d['g'][:,:,:,1]
    z=rates(d['g'])
    he=rates(d['he']).mean(axis=1)
    he_ok=np.isfinite(he).all(1)
    wt_ok=np.isfinite(z[:,4]).all(1)
    for i,sample in enumerate(LIBS):
        covered=n[:,i].max(1)>0
        paired=n[:,i].min(1)>0
        if i<4:
            choices=[('observed',covered,None),('He',covered&he_ok,he),
                     ('He_single',(n[:,i].sum(1)==1)&he_ok,he),('WT8ref',covered&wt_ok,z[:,4])]
        else:
            choices=[]
        choices.extend([('paired',paired,None),('unit_pair',(n[:,i]==1).all(1),None)])
        for mode,flag,ref in choices:
            yield units(mode,sample,flag,d,z[:,i],n[:,i],x,ref,d['g'][:,i,:,0])
    for a,b in PAIRS:
        sample=LIBS[b]+'_vs_'+LIBS[a]
        common=(n[:,a]>0)&(n[:,b]>0)
        yield units('same_strand',sample,common.any(1),d,z[:,b]-z[:,a],common,x)
        # Match each of four genotype comparisons on the window. This sensitivity
        # uses different dyads when no single CpG is shared within that window.
        def reduce(i):
            sel=n[:,i].max(1)>0
            loc=np.flatnonzero(sel)
            start,v=window_average(d['pos'][loc],np.nanmean(z[loc,i],axis=1))
            return loc[start],v
        c,u=reduce(a)
        m,v=reduce(b)
        _,j,k=np.intersect1d(d['pos'][c]//500,d['pos'][m]//500,return_indices=True,assume_unique=True)
        idx=c[j]
        assert np.array_equal(d['tags'][idx],d['tags'][m[k]])
        yield 'same_window',sample,dict(tags=d['tags'][idx],gap=v[k]-u[j])


def packet(q,mode,choose):
    i=np.flatnonzero(choose)
    stat=np.zeros(K+L+P*(P+L)+len(CLASSES)*len(RESTRICTED))
    if not len(i):
        return stat
    if mode=='same_window':
        stat[1]=len(i)
        stat[K+1]=q['gap'][i].sum()
        return stat
    stat[:K]=q['counts'][i].sum(axis=0)
    x,y=q['x'][i],q['y'][i]
    first,vals=window_average(q['pos'][i],y[:,0])
    stat[1]=len(first)
    stat[K:K+L]=y.sum(0)
    stat[K+1]=vals.sum()
    if mode=='observed':return stat
    begin=K+L
    end=begin+P*(P+L)
    stat[begin:end]=(x.T@np.column_stack([x,y])).ravel()
    sign=np.sign(x[:,1])
    eligible=abs(x[:,1])>=1
    selected=sign*x[:,3]
    for j,flag in enumerate([eligible&(selected>=.5),eligible&(selected<=-.5)]):
        u=i[flag]
        pos=(sign[flag]<0).astype(int)
        hi,lo=q['measured'][u,pos],q['measured'][u,1-pos]
        have_hi,have_lo=q['n'][u,pos],q['n'][u,1-pos]
        paired=have_hi&have_lo
        a=hi[paired];b=lo[paired]
        counts=[len(u),have_hi.sum(),have_lo.sum(),(hi>0).sum(),(lo>0).sum(),
                (a>b).sum(),(a<b).sum(),(a==b).sum(),hi.sum(),lo.sum()]
        totals=sign[flag]@y[flag][:,[4,3,5]]
        p=end+j*len(RESTRICTED)
        stat[p:p+len(RESTRICTED)]=np.r_[counts,totals]
        if mode in PAIRED:
            assert counts[5]+counts[6]+counts[7]==len(u)
            np.testing.assert_allclose(totals[0],hi.sum()-lo.sum(),atol=1.e-7)
    return stat


def estimates(s,mode):
    """For tiny sets retain raw totals but suppress intervals and unstable coefficients."""
    support=dict(zip(COUNTS,s[0,:K].astype(int)))
    result={}
    if (s[:,1]>=30).all():
        result['window_T']=s[:,K+1]/s[:,1]
    if mode=='same_window':return result,dict(windows=support['windows'])
    if mode=='same_strand':
        support={k:v for k,v in support.items() if k in ['dyads','windows','plus','minus','both']}
    nn=s[:,0]
    if nn.min()>=30:
        result['T']=s[:,K]/nn
        if mode in REFERENCE:
            result['placed_T']=s[:,K+2]/nn
            result['T_minus_reference']=result['T']-result['placed_T']
    if mode=='observed':return result,support
    end=K+L+P*(P+L)
    mat=s[:,K+L:end].reshape(20,P,P+L)
    if nn.min()>=100:
        xx,xy=mat[:,:,:P],mat[:,:,P:]
        assert np.linalg.cond(xx).max()<1.e4
        b=np.linalg.solve(xx,xy)
        np.testing.assert_allclose(xx@b,xy,atol=1.e-6)
        for j,name in enumerate(COEFS):
            result[name]=b[:,j,4]
        if mode in REFERENCE or mode=='same_strand':
            # Effect expected from uneven strand sampling under a constant
            # shift relative to the reference, with no change of strand gap.
            change=result['T_minus_reference'] if mode in REFERENCE else result['T']
            for name in ('A','A21'):
                j=COEFS.index(name)
                result[name+'_sampling']=2*change*b[:,j,5]
                result[name+'_centered']=result[name]-result[name+'_sampling']
                result[name+'_imbalance']=100*b[:,j,5]
                if mode in REFERENCE:
                    result[name+'_reference']=b[:,j,3]
                    result[name+'_net']=result[name+'_centered']-result[name+'_reference']
    for j,label in enumerate(CLASSES):
        start=end+j*len(RESTRICTED)
        data=dict(zip(RESTRICTED,s[:,start:start+len(RESTRICTED)].T))
        for k,v in data.items():
            if not k.endswith('sum') and (mode in PAIRED or k in ['count','high_n','low_n']):
                support[label+'_'+k]=int(v[0])
        if mode in PAIRED and data['count'][0]:
            support[label+'_raw_gap']=data['gap_sum'][0]/data['count'][0]
        if data['count'].min()<30 or nn.min()<30:continue
        result[label]=data['gap_sum']/data['count']
        if mode in PAIRED:
            result[label+'_high']=data['high_rate_sum']/data['count']
            result[label+'_low']=data['low_rate_sum']/data['count']
        if mode in REFERENCE or mode=='same_strand':
            change=result['T_minus_reference'] if mode in REFERENCE else result['T']
            result[label+'_centered']=result[label]-2*change*data['imbalance_sum']/data['count']
        if mode in REFERENCE:
            result[label+'_reference']=data['reference_gap_sum']/data['count']
    return result,support


def add_groups(cells,mode,group,sample,metric,a):
    cells[mode,group,sample,metric]=a


def report(stats):
    screens=defaultdict(dict);support=[]
    for (mode,group,sample,screen),series in stats.items():
        z=omissions(np.stack(series))
        res,denom=estimates(z,mode)
        support.append(dict(mode=mode,group=group,sample=sample,screen=screen,**denom))
        for key,val in res.items():
            screens[mode,group,sample,key][screen]=val
    write(pd.DataFrame(support),OUT/'support.tsv.gz',float_format='%.10g')
    cells={}
    for key,v in screens.items():
        if len(v)==4:
            cells[key]=np.stack([v[s] for s in SCREENS])
    for mode,g,metric in sorted({(m,g,r) for m,g,_,r in cells}):
        if mode in SHARED:
            names=[LIBS[b]+'_vs_'+LIBS[a] for a,b in PAIRS]
            keys=[(mode,g,name,metric) for name in names]
            if all(k in cells for k in keys):
                add_groups(cells,mode,g,'difference',metric,np.mean([cells[k] for k in keys],axis=0))
        else:
            keys=[(mode,g,name,metric) for name in LIBS[:4]]
            if all(k in cells for k in keys):
                a,b,c,d=[cells[k] for k in keys]
                for name,y in [('control',(a+b)/2),('deletion',(c+d)/2),('difference',(c+d-a-b)/2)]:
                    add_groups(cells,mode,g,name,metric,y)
    for (mode,g,sample,metric),value in list(cells.items()):
        for first,second in CONTRASTS:
            if g==first and (mode,second,sample,metric) in cells:
                label=g+'_minus_'+second
                add_groups(cells,mode,label,sample,metric,value-cells[mode,second,sample,metric])
    rows=[];splits=[]
    for (mode,g,sample,metric),value in sorted(cells.items()):
        label=dict(mode=mode,group=g,sample=sample,metric=metric)
        rows.append(dict(**label,**summary(value)))
        if '_minus_' not in g:
            splits.append(dict(**label,**dict(zip(SCREENS,value[:,0]))))
    table=pd.DataFrame(rows)
    assert not table.duplicated(['mode','group','sample','metric']).any()
    write(table,OUT/'effects.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(splits),OUT/'splits.tsv.gz',float_format='%.10g')
    display=table.query("sample=='difference' and metric in ['A','A_net','T','window_T','aligned','opposed']"
                        " and group in ['gain','stable','loss','gain_KR','gain_Aclow']")
    print(display.round(3).to_string(index=False))


def main():
    delta,_=score_table()
    stats=defaultdict(list)
    for chrom,d in data():
        x=matrix(d,delta)
        for mode,sample,q in selections(d,x):
            packet_all=None
            for group,screen,flag in groups(q):
                if group!='all' or packet_all is None:
                    value=packet(q,mode,flag)
                    if group=='all':packet_all=value
                else:value=packet_all
                stats[mode,group,sample,screen].append(value)
        print('measured',chrom,len(d['pos']))
    report(stats)


if __name__=='__main__':main()
