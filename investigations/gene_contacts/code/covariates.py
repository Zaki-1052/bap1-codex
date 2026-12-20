# investigations/gene_contacts/code/covariates.py
"""Normal profiles do not depend on the lab's DNA samples or the direction of contacts."""
from inputs import read,save,TARGET,TEMP,TRACK
from similarity import load,preferences,weights,counts,collapsed
from strength import grid,masks,interval,contrast,COLUMNS
from residuals import GENE,EARLY,features,residuals,responses
import pandas as pd
import numpy as np
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

GC=['P7_gc','P14_gc','adult_gc']
OTHER=['P7_other','P14_other','adult_other']
CHIP=['ac10','ac14','ac20']
LOCAL=['cov_c','near_100_c','near_500_c']
SELECTION=['all','other','same','P13_other15','P13_same15','both_other15']


def panel():
    t,v=load('grid')
    d,p=grid(t)
    z=read(TARGET/'states.parquet')
    a=read(TARGET/'external.parquet')
    keys=['gene_id','chrom','start','gene']
    pd.testing.assert_frame_equal(a[keys],z[keys])
    z=z.join(a.drop(columns=keys))
    features(d,z,'P',range(4))
    for key in GC+OTHER+CHIP+['ar_tpm',*LOCAL]:
        z[key+'2']=z[key]**2
    return d,t,v,z,p


def predict():
    d,t,v,z,p=panel()
    formula={'shape':GENE,'P12':GENE+EARLY}
    terms={'granule':GC,'other':OTHER,'P7':GC[:1],'adult':GC[-1:],
           'acetyl':CHIP,'external':GC+OTHER+CHIP,'own': ['ar_tpm'],'local':LOCAL,
           'both':LOCAL+['ar_tpm'],'joint':GC+OTHER+CHIP+LOCAL+['ar_tpm']}
    for name,cols in terms.items():
        squares=cols+[k+'2' for k in cols]
        formula[name]=GENE+EARLY+squares
        if name in ['granule','other','acetyl','external']:
            formula[name+'_only']=GENE+squares
    good=z[formula['joint']].notna().all(axis=1).to_numpy()
    print('common bins',good.sum(),'triples',good[p].all(axis=1).sum(),flush=True)
    y=responses(d,'all')
    ys=np.column_stack([y['T'],y['F']])
    res={}; scores=[]
    for name,x in {'raw':[],**formula}.items():
        assert len(x)==len(set(x))
        if x:
            arr,q=residuals(z.loc[good,x].to_numpy('f8'),ys[good],d.chrom.to_numpy()[good])
        else:
            arr=ys[good]
            q=np.full(4,np.nan)
        for j,lab in enumerate(['T1','T2','F1','F2']):
            vals=np.full(len(z),np.nan)
            vals[good]=arr[:,j]
            res[name+'_'+lab]=vals
            scores.append([name,lab,q[j],good.sum(),','.join(x)])
        print('fitted',name,q,flush=True)
    save(pd.DataFrame(scores,columns=['model','outcome','q2','bins','terms']),'reference_model.tsv')
    save(pd.concat([d[['chrom','start','gene']],pd.DataFrame(res)],axis=1),'reference_residuals.parquet')


def subset(part):
    t,_=load('grid')
    d,p=grid(t)
    x=read(TARGET/'reference_residuals.parquet')
    pd.testing.assert_frame_equal(x[['gene','chrom','start']],d[['gene','chrom','start']])
    ok=np.isfinite(x.raw_T1.to_numpy())[p].all(axis=1)
    pref=masks(preferences(t,'ice_area'),False)
    output=[]
    for model in read(TARGET/'reference_model.tsv').model.unique()[part::4]:
        zs={k:x[[model+'_'+k+j for j in ['1','2']]].to_numpy()[p] for k in ['F','T']}
        for key in SELECTION:
            contrast(t,zs,ok&pref[key],[model,key],output)
        print('summarized',model,flush=True)
    pd.DataFrame(output,columns=COLUMNS).to_parquet(TEMP/f'reference_{part}.parquet',index=False)


def expression():
    d,t,v,z,pos=panel()
    ok=z[GC+OTHER].notna().all(axis=1).to_numpy()[pos].all(axis=1)
    masked=masks(preferences(t,'ice_area'),False)
    data=counts(d)
    output=[]; effects=[]
    for source in ['adult_gc','adult_other']:
        x=z[source].to_numpy()[pos]
        assert np.array_equal(x[ok,0],x[ok,1])
        sign=np.sign(x[:,0]-x[:,2])
        mag=np.abs(x[:,0]-x[:,2])
        for scope,sel in [('near',mag<=1.),('apart',mag>=2.)]:
            for key in SELECTION:
                yes=ok&sel&masked[key]
                q={k:v[k] for k in ['T','F']}
                contrast(t,q,yes,[source+'_'+scope,key],output)
                if scope!='apart':
                    continue
                p=pos[yes]
                genes=t.focal.to_numpy()[yes]
                c=t.cc.to_numpy()[yes]
                w=weights(genes)
                # Split direction as well as pooling. Both positions are equidistant
                # from the center. The weaker-expression arm can be the same gene.
                for direction,keep in [('all',np.ones(len(c),bool)),('strong_center',sign[yes]>0),('weak_center',sign[yes]<0)]:
                    if len(np.unique(genes[keep]))<40 or len(np.unique(c[keep]))<10:
                        continue
                    counts0=[int(sum(keep)),int(len(np.unique(genes[keep])))]
                    wt=weights(genes[keep])
                    for chem,signal in data.items():
                        delta=signal[:,4:]-signal[:,:4]
                        central,inside,outside=np.moveaxis(delta[p[keep]],1,0)
                        a=sign[yes][keep,None]
                        high=np.where(a>0,inside,outside)
                        low=np.where(a>0,outside,inside)
                        for name,val in [('focal',central),('same',inside),('other',outside),('high',high),
                                         ('low',low),('high_low',high-low)]:
                            obj=collapsed(np.column_stack([wt,wt[:,None]*val]),c[keep])
                            mean=obj[:,1:]/obj[:,:1]
                            effects.append([source,key,direction,chem,name,*counts0,*interval(mean.mean(axis=1)),
                                            *mean[0]])
    save(pd.DataFrame(output,columns=COLUMNS).rename(columns={'population':'selection'}),'expression_groups.tsv')
    tab=pd.DataFrame(effects,columns=['source','group','direction','outcome','which','rows','genes','mean',
                                    'lo','hi','F1','F2','M1','M2'])
    save(tab,'expression_amplitude.tsv')
    print(tab.query("direction=='all' and which=='high_low' and outcome in ('F','T')").round(3).to_string(index=False))
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'sources_effects.tsv')


def run(k):
    subprocess.run([sys.executable,'-Bu',__file__,str(k)],check=True)


if __name__=='__main__':
    if len(sys.argv)>1:
        if sys.argv[1]=='expr':
            expression()
        else:
            subset(int(sys.argv[1]))
    else:
        predict()
        with ThreadPoolExecutor(5) as executor:
            list(executor.map(run,[0,1,2,3,'expr']))
        q=pd.concat([pd.read_parquet(TEMP/f'reference_{i}.parquet') for i in range(4)],ignore_index=True)
        q=q.rename(columns={'population':'model'}).sort_values(['model','group','target','stat'])
        save(q,'reference_comparisons.tsv')
        print(q.query("stat=='rho_gap' and group in ['all','other','P13_other15']").pivot(
            index='model',columns=['group','target'],values='value').round(3).to_string())
