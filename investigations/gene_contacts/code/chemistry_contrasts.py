# investigations/gene_contacts/code/chemistry_contrasts.py
"""Orthogonal total-CG differences in frozen normal-acetylation tails of the same genes."""
from itertools import product
import numpy as np
import pandas as pd
from scipy.stats import t
from inputs import read,save,TARGET
from strength import interval

MARKS=['ac20','P21ratio']
PILOT=['ctrl_3139','ctrl_3200','mut_3391','mut_3201']
EM=[g+'_'+p for g in ['ctrl','mut'] for p in ['F1','F2','M1','M2']]

def get_counts(x,labels):
    cols=[k+'_'+side+'_'+metric for k in labels for side in ['p','m'] for metric in ['mod','n']]
    values=x[cols].to_numpy('f8').reshape(len(x),len(labels),2,2)
    assert np.isfinite(values).all() and np.all((values[...,0]>=0)&(values[...,1]>=values[...,0]))
    return values[...,0],values[...,1]

def evo(x):
    a=x[[f'T{i}' for i in range(8,16)]].to_numpy('f8')
    return a[:,4:]-a[:,:4]

def calc(x,v,name,stats):
    """Columns are independent calculations on the same genomic support and weight."""
    assert np.isfinite(v.to_numpy()).all()
    for ref in MARKS:
        side=x[ref+'_tail'].to_numpy()
        top=x[ref+'_q'].eq(5).to_numpy()
        use=side!=0
        genes=x.gene.to_numpy()
        ch=x.chrom.str[3:].astype(int).to_numpy()
        values=v.to_numpy()
        for method in ['paired_genes','sites']:
            pieces={}
            for label,h in [('top',top),('rest',~top)]:
                select=use&h
                if method=='paired_genes':
                    valid=np.intersect1d(genes[select&(side>0)],genes[select&(side<0)])
                    select&=np.isin(genes,valid)
                n=len(np.unique(genes[select]))
                sizes=[int((select&(side==j)).sum()) for j in [1,-1]]
                nc=len(np.unique(ch[select]))
                tags=dict(**name,ranking=ref,weight=method,group=label,genes=n,
                          high_sites=sizes[0],low_sites=sizes[1],chromosomes=nc)
                if nc<10 or min(sizes)<30 or (n<30 and method=='paired_genes'):
                    stats.append({**tags,'measure':'insufficient'})
                    continue
                outputs=[]
                for j in [1,-1]:
                    k=select&(side==j)
                    if method=='paired_genes':
                        g=genes[k]
                        w=1./np.bincount(g)[g]
                        assert np.isclose(w.sum(),n)
                    else:
                        w=np.ones(k.sum())
                    c=ch[k]
                    m=np.column_stack([w,values[k]*w[:,None]])
                    blocks=np.array([np.bincount(c,weights=z,minlength=20)[1:] for z in m.T]).T
                    total=blocks.sum(0)
                    kk=np.vstack([total,total-blocks])
                    assert np.min(kk[:,0])>0
                    outputs.append(kk[:,1:]/kk[:,:1])
                a,b=outputs
                gap=a-b
                active=np.unique(ch[select])
                pieces[label]=(tags,gap,active)
                for j,key in enumerate(v.columns):
                    r,l,u=interval(gap[np.r_[0,active],j])
                    stats.append({**tags,'measure':key,'high':a[0,j],'low':b[0,j],'gap':r,'lo':l,'hi':u})
            if len(pieces)==2:
                _,a,c=pieces['top'];_,b,d=pieces['rest']
                active=np.union1d(c,d)
                for j,key in enumerate(v.columns):
                    r,l,u=interval((a-b)[np.r_[0,active],j])
                    stats.append({**name,'ranking':ref,'weight':method,'group':'top_minus_rest',
                        'measure':key,'chromosomes':len(active),'gap':r,'lo':l,'hi':u})

def deep(z,stats):
    x=z[z.EM].copy().reset_index(drop=True)
    m,n=get_counts(x,EM)
    y=evo(x)
    for panel,scope in [('random',x.background),('developmental',x['tail'])]:
        for dep in [1,3]:
            use=(n.min((1,2))>=dep)&scope.to_numpy()
            obs=100*m[use]/n[use]
            a=obs.mean(2)
            diff=a[:,4:]-a[:,:4]
            eq=100*m[use].sum(2)/n[use].sum(2)
            alternative=eq[:,4:]-eq[:,:4]
            vals={}
            typed=y[use]
            for prefix,d in [('EM',diff),('evoC',typed),('EM_minus_evoC',diff-typed),
                             ('EM_by_depth',alternative)]:
                for j,tag in enumerate(['F1','F2','M1','M2']):
                    vals[prefix+'_'+tag]=d[:,j]
                vals[prefix]=d.mean(1)
                vals[prefix+'_female']=d[:,:2].mean(1)
                vals[prefix+'_male']=d[:,2:].mean(1)
            calc(x[use].reset_index(drop=True),pd.DataFrame(vals),
                 dict(assay='EM',panel=panel,minimum=dep,samples='all'),stats)

def pilot(z,stats):
    x=z[z.pilot].copy().reset_index(drop=True)
    m,n=get_counts(x,['W_'+k for k in PILOT])
    y=evo(x)
    totals=n.sum(2)
    for pair,arms in [('matched_1',[0,2]),('matched_2',[1,3]),('cross_1',[0,3]),('cross_2',[1,2]),('all_four',[0,1,2,3])]:
        for kind in ['dyad','same_strand']:
            if kind=='dyad':
                use=totals[:,arms].min(1)>0
                obs=100*m[use][:,arms].sum(2)/totals[use][:,arms]
            else:
                mask=n[:,arms].min(1)>0
                use=mask.any(1)
                rates=100*m[use][:,arms]/np.maximum(1,n[use][:,arms])
                obs=(rates*mask[use,None,:]).sum(2)/mask[use].sum(1,keepdims=True)
            a,b=np.split(obs,2,axis=1)
            v=(b-a).mean(1)
            vals={'WGBS':v,'evoC':y[use].mean(1),'evoC_female':y[use,:2].mean(1),
                  'evoC_male':y[use,2:].mean(1),'WGBS_minus_evoC':v-y[use].mean(1)}
            if pair=='all_four':
                vals['WGBS_pair_1']=b[:,0]-a[:,0]
                vals['WGBS_pair_2']=b[:,1]-a[:,1]
            elif pair.startswith('matched'):
                vals['evoC_shared_male_pool']=y[use,arms[0]+2]
            calc(x[use].reset_index(drop=True),pd.DataFrame(vals),
                 dict(assay='WGBS',panel=kind,minimum=1,samples=pair),stats)

def main():
    z=read(TARGET/'chemistry_sites.parquet')
    assert z.pos.ge(z.start).all() and (z.pos<z.start+5000).all()
    assert not z.duplicated(['chrom','pos']).any()
    rows=[]
    deep(z,rows)
    pilot(z,rows)
    allres=pd.DataFrame(rows)
    save(allres,'chemistry_check.tsv')
    e=allres.query("assay=='EM' and weight=='paired_genes' and group=='top' and measure in ['EM','evoC','EM_minus_evoC']")
    print('EM, both local tails of the same genes',flush=True)
    print(e.round(4).to_string(index=False))
    q=allres.query("assay=='WGBS' and weight=='paired_genes' and group=='top' and ranking=='ac20' and measure in ['WGBS','evoC','evoC_female','insufficient']")
    print(q.round(4).to_string(index=False))
    s=allres.query("assay=='EM' and group=='top' and ranking=='ac20' and weight=='paired_genes' and panel=='random' and minimum==1")
    print(s.round(3).to_string(index=False))
    print('Insufficient support rows',allres.measure.eq('insufficient').sum(),len(allres))

if __name__=='__main__':
    main()
