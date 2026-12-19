# investigations/tet_reference/code/spatial.py
"""Fixed loci and chromosome block resampling. No TKO biological intervals."""
from measure_pc import *
from scipy.stats import t
BOOT=np.random.default_rng(966).multinomial(19,[1/19]*19,size=2000)

def panels(e):
    targets={'pc':['early','late','both'],'frank':['early','late'],'gc':['early','late'],'atac':['gain','loss','other']}
    for source,cats in targets.items():
        for cat in cats:
            key=source+'_'+cat
            subset=e.source.eq(source)&e.category.eq(cat)
            yield key,subset
            if source=='pc':
                yield key+'_distal',subset&e.distal
                yield key+'_narrow',subset&e.width.le(500)
                yield key+'_isolated',subset&e.isolated
                for i in [0,2]:
                    yield key+'_p7_'+str(i),subset&e.pc7.eq(i)
                    yield key+'_p7_'+str(i)+'_distal',subset&e.pc7.eq(i)&e.distal
            else:
                for hist in ['early','late','both','neither']:
                    yield key+'_pc_'+hist,subset&e.pc_hist.eq(hist)

def intervals(a):
    s=a.groupby('chrom').sum().reindex(AUTO,fill_value=0)
    n=a.groupby('chrom').size().reindex(AUTO,fill_value=0)
    den=BOOT@n.to_numpy()
    assert (den>0).all()
    return (BOOT@s.to_numpy())/den[:,None]

def stats(x):
    names=[j for j in STAGES+EV if j+'_m' in x.columns]
    out={k+'_'+m:x[k+'_'+m] for k in names for m in MET}
    for k in names:out[k+'_s']=x[k+'_m']+x[k+'_h']
    for lab,a,b in [('pcDev','wt','p7'),('pcKO','tk','wt'),('baDev','aC','eC'),('baKO','aK','aC'),('baEarly','eK','eC')]:
        if a in names:
            for m in MET+['s']:out[lab+'_'+m]=out[a+'_'+m]-out[b+'_'+m]
    return pd.DataFrame(out)

def paired(name):
    d=pd.read_parquet((K if name=='libraries' else O)/f'{name}.parquet')
    e=read(O/'elements.tsv.gz')
    core=d[d.window=='core'].sort_values('id').set_index('id')
    flank=d[d.window=='flank'].sort_values('id').set_index('id')
    assert core.index.equals(e.index) and flank.index.equals(e.index)
    return e,core,flank

def aggregate_profiles(name,min_core=1):
    e,c,f=paired(name)
    eligible=(c.n>=min_core)&(f.n>=min_core)
    u=stats(c)
    v=stats(f)
    cols=u.columns
    rows=[]
    samples={}
    for label,mask in panels(e):
        sel=mask&eligible
        if sel.sum()<35:continue
        for window,x in [('core',u),('flank',v),('coreMinusFlank',u-v)]:
            val=x[sel].copy()
            blocks=intervals(val.assign(chrom=e.chrom[sel]))
            samples[(label,window)]=(val.mean().values,blocks)
            lo,hi=np.quantile(blocks,[.025,.975],axis=0)
            for j,col in enumerate(cols):
                rows.append(dict(support=name,minimum=min_core,group=label,n_selected=mask.sum(),n=sel.sum(),core_sites=c.n[sel].sum(),flank_sites=f.n[sel].sum(),window=window,key=col,estimate=val[col].mean(),lo=lo[j],hi=hi[j],pos=(val[col]>1e-6).sum(),neg=(val[col]<-1e-6).sum()))
    contrasts=[]
    for a,b in [('pc_late','pc_early'),('pc_late_p7_0','pc_late_p7_2'),('pc_late_p7_0_distal','pc_both_p7_2_distal'),('pc_late','pc_both'),('gc_late','gc_early'),('frank_late','frank_early'),('atac_loss','atac_gain')]+[(z+'_pc_late',z+'_pc_neither') for z in ['atac_loss','gc_late','frank_late']]:
        for window in ['core','flank','coreMinusFlank']:
            if (a,window) not in samples or (b,window) not in samples:continue
            m1,v1=samples[(a,window)]
            m2,v2=samples[(b,window)]
            lo,hi=np.quantile(v1-v2,[.025,.975],axis=0)
            for j,col in enumerate(cols):
                contrasts.append(dict(support=name,minimum=min_core,group1=a,group0=b,window=window,key=col,estimate=m1[j]-m2[j],lo=lo[j],hi=hi[j]))
    return pd.DataFrame(rows),pd.DataFrame(contrasts)

def early_half(y):
    # Four early pools per group with two of each sex. No pairing
    # assumption within a sex stratum. OLS residual df = 8-3.
    z=np.column_stack((np.ones(8),np.repeat([0,1],4),np.tile([0,0,1,1],2)))
    coef=np.linalg.lstsq(z,y,rcond=None)[0]
    var=np.sum((y-z@coef)**2)/5
    assert np.isclose(coef[1],y[4:].mean()-y[:4].mean())
    return t.ppf(.975,5)*np.sqrt(var*.5)

def library_profiles():
    e,c,f=paired('libraries')
    c=c.select_dtypes(include='number')
    f=f.select_dtypes(include='number')
    sel=(c.n>0)&(f.n>0)
    c=c[sel].copy()
    f=f[sel].copy()
    e=e[sel].copy()
    delta=c-f
    rows=[]
    for label,mask in panels(e):
        ids=mask
        for window,d in [('core',c),('flank',f),('coreMinusFlank',delta)]:
            z=d[ids].mean()
            for met in MET+['s']:
                a=np.array([z[f'lib{k}_m'] for k in range(16)])
                b=np.array([z[f'lib{k}_h'] for k in range(16)])
                y={'m':a,'h':b,'s':a+b}[met]
                for i,stage in enumerate(['P12','adult']):
                    libs=y[8*i:8*(i+1)]
                    diff=libs[4:]-libs[:4]
                    half=t.ppf(.975,3)*diff.std(ddof=1)/2 if stage=="adult" else early_half(libs)
                    rows.append(dict(group=label,window=window,key=met,stage=stage,n=ids.sum(),estimate=diff.mean(),lo=diff.mean()-half,hi=diff.mean()+half,**{f'lib{j+8*i}':x for j,x in enumerate(libs)}))
    write(pd.DataFrame(rows),O/'paired_libraries.tsv.gz')

if __name__=='__main__':
    a,b=zip(*[aggregate_profiles(n,k) for n,k in [('common',1),('pconly',1),('strict',1),('common',3)]])
    out=pd.concat(a)
    print(out.query("support=='common' and minimum==1 and key=='pcKO_h'").pivot(index=['group','n'],columns='window',values='estimate').round(2).to_string())
    write(out,O/'paired.tsv.gz')
    write(pd.concat(b),O/'paired_contrasts.tsv.gz')
    library_profiles()
