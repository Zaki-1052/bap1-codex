# investigations/nuclear/contact_effects.py
"""Separate trans abundance from preferential association and test sample-level differences directly."""
from network import *
from scipy.stats import t as student
from itertools import combinations

MEASURES=['uniform','supply','preference','block_mean']
FOCI=[(g,'enh') for g in SETS]+[(g,'gene') for g in SETS]
FOCI+= [(k,k) for k in SETS if k not in ['enh','gene']]
CONTROLS=[('enh','gene'),('enh','lab'),('enh','hgd'),('strong','NC'),('weak','NC'),('strong','weak'),
          ('etv_loss','etv_gain'),('etv1_tx_loss','etv1_tx_gain'),('etv1_tx_loss','brd4_tx_loss')]
CODES={k:j for j,k in enumerate(SETS)}
PRESENT=SETS+['all']
SCORE=[*MEASURES,'obs','unif_exp','cond_exp','possible']
COMBINATIONS=np.zeros((20,6))
for j,g in enumerate(combinations(np.arange(6),3)):COMBINATIONS[j,list(g)]=1.

def blocks(x,nets):
    # Four axes are source chromosome, partner chromosome, source annotation and partner annotation.
    n=nets[:,-1]
    total=x[:,:,-1,-1]
    sum_i=x[:,:,:,-1]
    sum_j=x[:,:,-1,:]
    assert np.all(n>0) and np.all(total[~np.eye(N,dtype=bool)]>0)
    slow=total.copy()
    np.fill_diagonal(slow,1.)
    bysize=nets[:,None,:,None]*nets[None,:,None,:]
    bysize[np.arange(N),np.arange(N)]=0
    avg=total/(n[:,None]*n[None,:])
    uniform=bysize*avg[:,:,None,None]
    product=sum_i[:,:,:,None]*sum_j[:,:,None,:]/slow[:,:,None,None]
    # The expected values use all interchromosomal pixels, including unobserved ones.
    oecount=x/np.where(avg>0,avg,1)[:,:,None,None]
    assert np.allclose(product[:,:,:,-1],sum_i)
    assert np.allclose(uniform[:,:,-1,-1],total)
    assert np.allclose(x,x.transpose(1,0,3,2))
    return np.stack([x,uniform,product,bysize,oecount],axis=-1)

def leaveout(mat):
    overall=mat.sum(axis=(0,1))
    delete=overall[None,:,:,:]-mat.sum(axis=0)-mat.sum(axis=1)
    # No cis contacts at all in the statistic.
    np.testing.assert_allclose(mat[np.arange(N),np.arange(N)],0.,atol=1.e-9)
    return np.concatenate([overall[None,...],delete],axis=0)

def tables(study,sample):
    folder=TM/study
    f=folder/(sample+'.npz')
    meta=json.loads((folder/(sample+'.json')).read_text())
    assert hash_file(f)==meta['blocks_sha'] and meta['details']['sample']==sample
    res=[]
    with np.load(f) as info:
        assert info['chrom'].tolist()==AUTO and info['names'].tolist()==PRESENT
        for scale in ['raw','balanced']:
            mat=blocks(info[scale],info['size'])
            vals=leaveout(mat)
            for source,target in FOCI:
                obs,eu,ec,pair,mean=vals[:,CODES[source],CODES[target],:].T
                assert all((a>0).all() for a in [obs,eu,ec,pair,mean])
                res.append(pd.DataFrame(dict(study=study,sample=sample,scale=scale,omit=['none']+AUTO,source=source,target=target,
                         obs=obs,unif_exp=eu,cond_exp=ec,possible=pair,block_mean=mean/pair,
                         uniform=obs/eu,preference=obs/ec,supply=ec/eu)))
    u=pd.concat(res,ignore_index=True)
    assert np.allclose(u.uniform,u.preference*u.supply)
    return u

def contrasts(d):
    out=[]
    for (s,m,t),a in d.groupby(['scale','sample','omit']):
        lab=dict(scale=s,sample=m,omit=t)
        z=a.set_index(['source','target'])
        assert z.index.is_unique
        for k in MEASURES:
            q=np.log2(z[k])
            e={}
            for i,j in FOCI:e[f'{i}_to_{j}']=q[i,j]
            for i,j in CONTROLS:
                e[i+'_vs_'+j+'_to_enh']=q[i,'enh']-q[j,'enh']
                e[i+'_vs_'+j+'_to_gene']=q[i,'gene']-q[j,'gene']
                e[i+'_vs_'+j+'_to_enh_over_gene']=e[i+'_vs_'+j+'_to_enh']-e[i+'_vs_'+j+'_to_gene']
                e[i+'_vs_'+j+'_self']=q[i,i]-q[j,j]
            e['enh_gene_mixing']=q['enh','enh']+q['gene','gene']-2*q['enh','gene']
            out.extend([dict(**lab,metric=k,contrast=name,log2=v) for name,v in e.items()])
    return pd.DataFrame(out)

def perm(x):
    # Enumerate all allocations of 3 of 6 within an age. No formal randomization inference.
    assert len(x)==6
    delta=((COMBINATIONS*2-1)@x)/3.
    obs=x[3:].mean()-x[:3].mean()
    assert np.min(abs(delta-obs))<1.e-8
    return (np.abs(delta)>=abs(obs)-1.e-9).mean()

def group_effects(samples):
    assert samples.shape==(4,3,20)
    groups=samples.mean(axis=1)
    # Rows P13 control, P13 mutant, adult control, adult mutant. Each log ratio is from one library.
    y=samples[:,:,0]
    mu=y.mean(axis=1)
    var=y.var(axis=1,ddof=1)/3
    spec=[('early',[0,1],[-1,1]),('adult',[2,3],[-1,1]),('control_dev',[0,2],[-1,1]),
          ('mutant_dev',[1,3],[-1,1]),('interaction',[0,1,2,3],[1,-1,-1,1])]
    rec=[]
    for name,ix,sign in spec:
        terms=var[ix]
        estimates=np.array(sign)@groups[ix]
        b=estimates[0]
        se=np.sqrt(terms.sum())
        dof=terms.sum()**2/(np.sum(terms**2)/2)
        margin=student.ppf(.975,dof)*se
        row=dict(test=name,log2=b,se=se,df=dof,lo=b-margin,hi=b+margin,
                 fold=np.exp2(b),percent=100*np.expm1(np.log(2)*b),
                 percent_lo=100*np.expm1(np.log(2)*(b-margin)),percent_hi=100*np.expm1(np.log(2)*(b+margin)),
                 nominal=2*student.sf(abs(b/se),dof),min_jk=estimates[1:].min(),max_jk=estimates[1:].max(),
                 n_same_sign=(np.sign(estimates[1:])==np.sign(b)).sum())
        if len(ix)==2:
            p,q=ix
            row.update(before_geo=np.exp2(mu[p]),after_geo=np.exp2(mu[q]),
                       worst=y[q].min()-y[p].max(),best=y[q].max()-y[p].min(),
                       omit_animal_min=min((y[p].min()-mu[p])/2,(mu[q]-y[q].max())/2)+b,
                       omit_animal_max=max((y[p].max()-mu[p])/2,(mu[q]-y[q].min())/2)+b)
            if name in ['early','adult']:row['allocation_fraction']=perm(y[ix].ravel())
        rec.append(row)
    return rec

def main(study):
    files,_=sources(study)
    r=pd.concat([tables(study,v[0]) for v in files],ignore_index=True)
    write(r,TAB/f'{study}_enrichment.tsv.gz')
    c=contrasts(r)
    write(c,TAB/f'{study}_contrasts.tsv.gz')
    if study.startswith('public'):
        diff=c.query("omit=='none'").pivot(index=['scale','metric','contrast'],columns='sample',values='log2')
        diff['d8']=diff[IDS[1]]-diff[IDS[0]]
        diff['d14']=diff[IDS[3]]-diff[IDS[2]]
        diff['development']=diff[IDS[2]]-diff[IDS[0]]
        diff['interaction']=diff.d14-diff.d8
        write(diff.reset_index(),TAB/f'{study}_changes.tsv')
        print(diff.reset_index().query("scale=='balanced' and contrast in ('strong_vs_NC_to_enh','enh_to_enh','gene_to_gene','etv1_tx_loss_to_enh')").round(3).to_string(index=False))
        return
    order=[age+'_'+s for age,s in product(AGES,SAMP)]
    rows=[]
    for (s,m,k),d in c.groupby(['scale','metric','contrast']):
        tab=d.pivot(index='sample',columns='omit',values='log2')
        y=tab.loc[order,['none']+AUTO].to_numpy().reshape(4,3,20)
        for row in group_effects(y):
            rows.append(dict(study=study,scale=s,metric=m,contrast=k,**row))
    out=pd.DataFrame(rows)
    assert np.isfinite(out[['log2','se','lo','hi','nominal','min_jk','max_jk']].to_numpy()).all()
    write(out,TAB/f'{study}_effects.tsv.gz')
    main=['enh_to_enh','gene_to_gene','enh_gene_mixing','strong_vs_NC_to_enh','etv1_tx_loss_vs_etv1_tx_gain_to_enh',
          'etv_loss_vs_etv_gain_to_enh','brd4_tx_loss_to_enh','lab_to_lab']
    sel=out.query("scale=='balanced' and contrast in @main and metric!='block_mean'")
    print(sel.pivot(index=['contrast','metric'],columns='test',values='percent').round(2).to_string())
    print('models',len(out),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('study',choices=['lab100','lab25','public_unmasked','public'])
    main(parser.parse_args().study)

