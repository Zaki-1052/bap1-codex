# investigations/polycomb/code/partners.py
"""Contact preferences among equidistant candidate partners of active H2AK119ub gains.
The equidistant comparison and shifted controls adapt the contacts study's mirror.py.
"""
from branches import *
from scales import BASEC,ADD

CC=W/'retained/contacts'
BANDS=[(2,4),(5,10),(11,20),(21,40),(41,80)]
HIC_SAMPLES=[f'{g}_M{k}' for g in ('ctrl','mut') for k in (1,2,3)]
SETS=[('P13','ice','ctrl'),('P13','ice','mut'),('adult','ice','ctrl'),('adult','ice','mut'),('P13','raw','ctrl'),('adult','raw','ctrl')]
# A partner has sign +1 to the right, -1 to the left. Contrast high minus low partner.
def preferences(v,side,ids,d):
    mid=v[ids,d-1,:]
    opp=v[np.maximum(0,ids-d),d-1,:]
    ix=[0,1,2] if side=='ctrl' else [3,4,5]
    r=mid[:,:,ix];l=opp[:,:,ix]
    a=r.mean(axis=2);b=l.mean(axis=2)
    use=(ids-d>=0)&(ids+d<len(v))&np.isfinite(a)&np.isfinite(b)
    # Add 0.1 O/E units to both partners. This limits preference when both contacts are sparse.
    orient=np.where(use,(a-b)/(a+b+.2),0.)
    replicated=(np.sign(r-l)==np.sign(orient)[:,:,None]).sum(axis=2)>=2
    return orient,use,replicated
def raw_panel():
    names={m:tracknames('me3','ctrl',m)+tracknames('me3','mut',m) for m in ['adult','P12']}
    allnames=names['adult']+names['P12']+tracknames('k36me2','ctrl')+tracknames('k36me2','mut')
    raw=pd.read_parquet(CC/'multi25.parquet',columns=[*COLUMNS,'clean',*allnames],use_threads=False)
    x=raw.loc[raw.clean].copy().reset_index(drop=True)
    assert (x.end-x.start==25000).all() and x.start.mod(25000).eq(0).all()
    assert not x.duplicated(['chrom','start']).any()
    out=x[COLUMNS].copy()
    for age,prefix in [('adult','A'),('P12','P')]:
        vals=np.log2(1+x[names[age]].to_numpy(dtype='f8')).reshape(len(x),2,4)
        out[prefix+'_wt']=vals[:,0].mean(axis=1)
        changes=vals[:,1]-vals[:,0]
        out[prefix+'_diff']=changes.mean(axis=1)
        for k in range(2):
            out[prefix+str(k)+'_diff']=changes[:,k*2:k*2+2].mean(axis=1)
            out[prefix+str(k)+'_wt']=vals[:,0,k*2:k*2+2].mean(axis=1)
    k36=np.log2(1+x[allnames[-10:]].to_numpy(dtype='f8')).reshape(len(x),2,5)
    out['Kdiff']=(k36[:,1]-k36[:,0]).mean(axis=1)
    assert np.isfinite(out.drop(columns='chrom')).all().all()
    return out

def make_features(use):
    d=test_frame(use)
    d=d.assign(bin=d.center//25000)
    eligible=d.sort_values(['ac_c','center'],ascending=[False,True]).drop_duplicates(['chrom','bin']).reset_index(drop=True)
    print('eligible peaks',len(d),'unique central 25 kb bins',len(eligible),flush=True)
    panel=raw_panel()
    boundaries={age:read(M/f'tads/results/{tag}/consensus/consensus_control.tsv') for age,tag in [('P13','early'),('adult','late')]}
    refs=[CC/'multi25.parquet',M/'tads/results/early/consensus/consensus_control.tsv',M/'tads/results/late/consensus/consensus_control.tsv']
    features=[];pairs=[]
    for chrom,block in eligible.groupby('chrom'):
        w=panel[panel.chrom==chrom]
        # The 5 kb input has a partial last bin. Coarsen all groups of five as in band25.py.
        n=((LENGTHS[chrom]+4999)//5000)//5
        known=np.zeros(n,bool)
        ix=w.start.to_numpy()//25000
        known[ix]=True
        signals={k:np.full(n,np.nan) for k in ['A0_diff','A1_diff','A0_wt','A1_wt','P_wt','P_diff','Kdiff']}
        for name in signals:signals[name][ix]=w[name].to_numpy()
        valid=block.bin.lt(n)
        good=np.zeros(len(block),bool)
        good[valid]=known[block.loc[valid,'bin'].to_numpy()]
        q=block[good].reset_index(drop=True)
        center=q.bin.to_numpy()[:,None]
        local=q[['me3_a_d','me3_b_d']].to_numpy()
        for age,scheme,gt in SETS:
            src=CC/f'band25/{age}_{scheme}_{chrom}.npz'
            refs.append(src)
            with np.load(src) as raw:
                assert raw['samples'].tolist()==HIC_SAMPLES
                vals=raw['observed_expected'].astype(float)
            assert vals.shape==(n,80,6),(chrom,n,vals.shape)
            boundary=boundaries[age]
            coord=np.sort(boundary.loc[boundary.chr.eq(chrom),'Coordinate'].to_numpy())
            assert len(coord)>0 and len(np.unique(coord))==len(coord)
            regnum=np.searchsorted(coord,np.arange(n)*25000+12500)
            tag=f'{age}_{scheme}_{gt}'
            X={'landmark':q.landmark,'chrom':chrom,'method':tag}
            for a,b in BANDS:
                name=f'{a}_{b}'
                dist=np.arange(a,b+1)[None,:]
                left=(center-dist).clip(0,n-1);right=(center+dist).clip(0,n-1)
                pref,ok,rep=preferences(vals,gt,center,dist)
                ok&=known[left]&known[right]
                sign=np.sign(pref)
                high=(np.abs(pref)>=1/3)&rep&ok
                count=ok.sum(axis=1)
                den=np.maximum(count,1)
                X['N'+name]=count
                X['heterogeneity'+name]=np.sum(ok*pref**2,axis=1)/den
                boundaryR=(regnum[right]!=regnum[center])
                boundaryL=(regnum[left]!=regnum[center])
                test=(boundaryR!=boundaryL)
                stay=((sign>0)&~boundaryR)|((sign<0)&~boundaryL)
                perms={'observed':pref}
                for origin,offset in [('displace',10),('remote',n//2)]:
                    shifted=(center+offset)%n
                    alt,isok,_=preferences(vals,gt,shifted,dist)
                    perms[origin]=np.where(isok,alt,0.)
                for k,v in signals.items():
                    r=v[right]
                    l=v[left]
                    # Compute one contrast at each unsigned distance before averaging.
                    sym=np.where(ok,(r+l)/2,0.)
                    diff=np.where(ok,(r-l)/2,0.)
                    X['linear_'+k+'_'+name]=sym.sum(axis=1)/den
                    for typ,pr in perms.items():
                        X[typ+'_'+k+'_'+name]=(diff*pr).sum(axis=1)/den
                    if k not in ('A0_diff','A1_diff','P_wt'):continue
                    # Use distinct replicate halves at partner and focal locations.
                    focal=local[:,1-int(k[1])] if k.startswith('A') else local.mean(axis=1)
                    yy=focal[:,None]
                    sets={'all':high,'both_same':high&~boundaryR&~boundaryL,
                          'one_same_preferred':high&test&stay,'one_across_preferred':high&test&~stay,'both_across':high&boundaryR&boundaryL}
                    iq=np.arange(len(q))
                    for region,mask in sets.items():
                        nown=mask.sum(axis=1)
                        if not nown.any():continue
                        pos=nown>0
                        def avg(m):return np.where(mask,m,0.).sum(axis=1)[pos]/nown[pos]
                        p=np.where(sign>0,r,l);o=np.where(sign>0,l,r)
                        pairs.append(pd.DataFrame(dict(method=tag,chrom=chrom,band=name,category=region,
                                  signal=k,landmark=q.landmark.to_numpy()[pos],n=nown[pos],focal=focal[pos],favored=avg(p),other=avg(o),
                                  favored_sq=avg(p*p),other_sq=avg(o*o),favored_closer=avg((np.abs(yy-p)<np.abs(yy-o)).astype(float)),
                                  other_closer=avg((np.abs(yy-p)>np.abs(yy-o)).astype(float)))))
                # One complete example per chromosome and band using direct weighted averages as verification.
                selected=np.flatnonzero(count==dist.size)
                if selected.size:
                    i=selected[len(selected)//2]
                    c=center[i,0]; z=signals['A0_diff']
                    ss=slice(0,3) if gt=='ctrl' else slice(3,6)
                    tmp=[]
                    for delta in dist[0]:
                        l=vals[c-delta,delta-1,ss].mean()+.1
                        r=vals[c,delta-1,ss].mean()+.1
                        tmp.append((z[c+delta]*r+z[c-delta]*l)/(r+l))
                    np.testing.assert_allclose(np.mean(tmp),X['linear_A0_diff_'+name][i]+X['observed_A0_diff_'+name][i],atol=1e-9)
            features.append(pd.DataFrame(X))
        print('finished',chrom,len(q),flush=True)
    cols=pd.concat(features,ignore_index=True)
    assert not cols.duplicated(['landmark','method']).any()
    cols.to_parquet(RET/f'partner_features_{use}.parquet',compression='zstd',index=False)
    allpairs=pd.concat(pairs,ignore_index=True)
    assert not allpairs.duplicated(['method','band','category','signal','landmark']).any()
    allpairs.to_parquet(RET/f'partner_contrasts_{use}.parquet',compression='zstd',index=False)
    refs=sorted(set(refs))
    write(pd.DataFrame([dict(source=p,size=p.stat().st_size,sha256=hash_file(p)) for p in refs]),TAB/f'contact_sources_{use}.tsv')

def pair_correlation(q):
    # Equal weight per focal bin. Center on each chromosome to avoid chromosome-level offsets.
    u=q.groupby('chrom')[['focal','favored','other']].transform('mean')
    y=q.focal-u.focal
    h=q.favored-u.favored
    l=q.other-u.other
    denom=0.5*(q.favored_sq-u.favored**2+q.other_sq-u.other**2)
    sums=pd.DataFrame(dict(chrom=q.chrom,n=1,y=y*y,x=denom,more=y*h,less=y*l,close=q.favored_closer,far=q.other_closer)).groupby('chrom').sum()
    def transform(v):
        z=np.sqrt(v.more*0+v.x*v.y)
        return (v.more-v.less)/z
    s=sums.sum(axis=0)
    kk=len(sums)
    norm=np.sqrt(s.x*s.y)
    if norm<1e-10:return dict(n=len(q),n_pairs=q.n.sum(),nchr=kk)
    val=transform(s)
    rng=np.random.default_rng(19753)
    b=rng.multinomial(kk,np.ones(kk)/kk,size=2000)
    data=pd.DataFrame(b@sums.to_numpy(),columns=sums.columns)
    data=data[(data.x>1e-12)&(data.y>1e-12)]
    lo,hi=np.quantile(transform(data),[.025,.975])
    return dict(n=len(q),n_pairs=q.n.sum(),nchr=kk,favored=s.more/norm,other=s.less/norm,diff=val,low=lo,high=hi,
                closer=s.close/s.n,farther=s.far/s.n)

def analyze(use):
    pairs=pd.read_parquet(RET/f'partner_contrasts_{use}.parquet',use_threads=False)
    pairs['band']=pairs.band.astype(str)
    stats=[]
    for (method,band,category,sig),a in pairs.groupby(['method','band','category','signal']):
        if len(a)<50:continue
        stats.append(dict(method=method,band=band,category=category,signal=sig,**pair_correlation(a)))
    s=pd.DataFrame(stats)
    write(s,TAB/f'contact_covariance_{use}.tsv')
    print(s[s.method.eq('P13_ice_ctrl')&s.category.eq('all')].round(3).to_string(index=False))
    t=pd.read_parquet(RET/f'partner_features_{use}.parquet',use_threads=False)
    d=test_frame(use)
    out=[];chrall=[]
    for lang,aa in t.groupby('method'):
        a=d.merge(aa,on=['chrom','landmark'],validate='one_to_one')
        avail=[f'N{j}_{k}' for j,k in BANDS]
        a=a[a[avail].gt(0).all(axis=1)].reset_index(drop=True)
        if len(a)<100:continue
        core=BASEC+['atac_d','pc_d','e_me3_d','e_ub_d','e_ac_d','k36me2_d','ring_d','z_c','rna_cov_change','f_ac_d','f_ub_d']
        basic=['ub_d','ac_d','ub_c','ac_c','lnref','gc']+avail+[c for c in a if c.startswith('heterogeneity')]
        for i in (0,1):
            targets=[['me3_b_d','me3_a_d'][i]]
            for nm,base in [('short',basic),('full',list(dict.fromkeys(basic+core)))]:
                for test,key in [('change',f'A{i}_diff'),('prior','P_wt'),('baseline',f'A{i}_wt'),('early_delta','P_diff'),('K36','Kdiff')]:
                    f0=[c for c in a if c.startswith(f'linear_{key}_')]
                    assert len(f0)==len(BANDS)
                    ss={'local':base,'linear':base+f0}
                    for typ in ('observed','displace','remote'):
                        ss[typ]=base+f0+[v.replace('linear_',typ+'_') for v in f0]
                    # For the held-out chromosomes a leave-one-chromosome analysis has few groups.
                    # Each test is descriptive and uses the same prespecified ridge penalty.
                    from models import predict
                    pred={k:np.full(len(a),np.nan) for k in ss}
                    for c in a.chrom.unique():
                        held=a.chrom==c
                        for k,fs in ss.items():
                            pred[k][held]=predict(a[~held],a[held],fs,targets).ravel()
                    y=a[targets[0]].to_numpy()
                    den=(y-y.mean())**2
                    for lab,v in pred.items():
                        assert np.isfinite(v).all()
                        meta=dict(method=lang,fold=i,adjust=nm,partner=test,model=lab)
                        err=(y-v)**2
                        out.append(dict(**meta,n=len(a),q2=1-err.sum()/den.sum(),rho=st.spearmanr(y,v).statistic))
                        for c,ix in a.groupby('chrom').indices.items():
                            chrall.append(dict(**meta,chrom=c,n=len(ix),sst=den[ix].sum(),sse=err[ix].sum()))
        print(lang,len(a),flush=True)
    write(pd.DataFrame(out),TAB/f'contact_models_{use}.tsv')
    write(pd.DataFrame(chrall),TAB/f'contact_models_chrom_{use}.tsv.gz')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('use',choices=['training','holdout','all'])
    p.add_argument('--step',choices=['build','test'],required=True)
    args=p.parse_args()
    if args.step=='build':make_features(args.use)
    else:analyze(args.use)
