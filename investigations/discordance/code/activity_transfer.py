# investigations/discordance/code/activity_transfer.py
"""Do changes at the same position predict CG responses better than neighboring changes?"""
import os
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
import subprocess
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score
from activity_inputs import BANDS, TAB, table, manifest, elements

SCR=Path(os.environ['TMPDIR'])/'activity_transfer'
MARKS={'adult_ub':'U','adult_ac':'A','adult_atac':'O','P12_ub':'u','P12_ac':'a',
       'adult_k4':'K4','adult_k27':'K27','adult_k36me2':'K36','adult_z':'Z','adult_ring':'R1B'}
FOCUS=['U','A','O']
OTHERS=['K4','K27','K36','Z','R1B','u','a']


def marks(region):
    m=table(TAB/'marks.tsv').set_index('name')
    qc=table(TAB/'marks_qc.tsv').set_index('name')
    m=m.join(qc[['readable']],validate='one_to_one')
    m['assay']=m.stage+'_'+m.mark
    m=m[m.main & m.assay.isin(MARKS)]
    cols={}
    for band in BANDS+['full']:
        raw=table(TAB/f'chromatin_{band}.parquet').set_index('row').loc[region.ref]
        assert np.array_equal(raw.index,region.ref)
        for k,g in m.groupby('assay'):
            vals=[]
            for day,h in g.groupby('collection'):
                z=raw[h.index].to_numpy('f8')
                if h.kind.iloc[0]=='count':
                    sig=np.log2((z+.5)*1e6/h.readable.to_numpy())
                else:
                    assert h.kind.eq('track').all()
                    sig=np.log2(z+.05)
                values=[sig[:,h['gt'].eq(gt)].mean(1) for gt in ['ctrl','mut']]
                vals.append(values)
            ctrl,mut=np.mean(vals,axis=0)
            key=MARKS[k]+'_'+band
            cols[key+'_level']=.5*(ctrl+mut)
            cols[key]=mut-ctrl
    return pd.DataFrame(cols)


def terms(held,band,controls):
    base=controls[:]+[k+'_'+b+'_level' for b in BANDS for k in FOCUS]
    both=[k+'_'+b for b in BANDS for k in FOCUS]
    extra=[k+'_'+b+s for b in BANDS for k in OTHERS for s in ['','_level']]
    cac=['CAC_'+b for b in BANDS]
    models={}
    contrasts=[]
    def add(label,x):
        col=list(dict.fromkeys(x))
        assert len(col)==len(x)
        if label in models:
            assert models[label]==col
        models[label]=col
        return label
    def axis(label,core,areas,local,material):
        names=[k+'_'+b for b in areas for k in FOCUS]
        with_all=add(label,core+names)
        for group,which in material.items():
            for bname,sel in local:
                dropped={k+'_'+b for k in which for b in sel}
                remaining=[k for k in names if k not in dropped]
                without=add(label+'_without_'+group+'_'+bname,core+remaining)
                contrasts.append([label,group,bname,without,with_all])
    groups={'U':['U'],'activity':['A','O']}
    where=[('all',BANDS),('same',[band]),('others',[b for b in BANDS if b!=band])]
    axis('whole',controls+[k+'_full_level' for k in FOCUS],['full'],[('all',['full'])],groups)
    axis('bands',base,BANDS,where,groups)
    axis('other_marks',base+extra,BANDS,where,groups)
    axis('other_marks_CAC',base+extra+cac,BANDS,[('all',BANDS)],groups)
    contrasts.append(['other_marks','CAC','all','other_marks','other_marks_CAC'])
    for k in ['A','O']:
        remaining=[name for name in both if name!=k+'_'+band]
        without=add('bands_without_'+k,base+remaining)
        contrasts.append(['bands',k,'same',without,'bands'])
    for k,which in groups.items():
        plus=add('plus_whole_'+k,base+both+[h+'_full'+s for h in which for s in ('','_level')])
        contrasts.append(['bands','full_'+k,'extra', 'bands',plus])
    # Compare unique information from same-band and from all other bands directly.
    for label in ('bands','other_marks'):
        for k in groups:
            contrasts.append([label,k,'same_minus_others',label+'_without_'+k+'_same',label+'_without_'+k+'_others'])
    return models,contrasts


def prepare():
    d,_,out,z,adj=elements()
    m=marks(d)
    assert len(d)==13221 and d.id.is_unique and d.ref.is_unique
    x=pd.concat([d[['ref','chr_n']],z.astype('f8'),adj,m,out],axis=1)
    assert x.columns.is_unique and np.isfinite(x.to_numpy()).all()
    x.to_parquet(SCR/'x.parquet',index=False)
    base={j:list(z)+[k for k in adj if k[1]==str(3-j)] for j in [1,2]}
    rows=[]
    tests=[]
    for j in [1,2]:
        for b in BANDS:
            y=f'batch{j}_{b}'
            spec,comp=terms(j,b,base[j])
            for k,v in spec.items():
                assert y not in v and not any(col.startswith(('batch','T_','CC_')) for col in v)
                rows.append([y,k,','.join(v)])
            tests.extend([[y,*l] for l in comp])
    pd.DataFrame(rows,columns=['target','spec','features']).to_csv(
        TAB/'transfer_terms.tsv',sep='\t',index=False)
    pd.DataFrame(tests,columns=['target','model','block','position','lower','upper']).to_csv(
        TAB/'transfer_tests.tsv',sep='\t',index=False)
    manifest().to_csv(TAB/'transfer_files.tsv',sep='\t',index=False)
    print('Panel',x.shape,len(rows),'models',len(tests),'contrasts',flush=True)


def run(mode,target):
    x=pd.read_parquet(SCR/'x.parquet',use_threads=False)
    spec=table(TAB/'transfer_terms.tsv')
    y=x[target].to_numpy()
    fold=(x.chr_n.to_numpy()-1)%5
    pred={}
    for _,record in spec[spec.target==target].iterrows():
        a=x[record.features.split(',')].to_numpy('f8')
        out=np.full(len(y),np.nan)
        for j in range(5):
            tr=fold!=j
            if mode=='ridge':
                scale=StandardScaler().fit(a[tr])
                est=Ridge(alpha=.02*tr.sum(),solver='cholesky').fit(scale.transform(a[tr]),y[tr])
                out[~tr]=est.predict(scale.transform(a[~tr]))
            elif mode=='tree':
                est=HistGradientBoostingRegressor(max_iter=90,max_leaf_nodes=15,min_samples_leaf=100,
                       early_stopping=False,learning_rate=.08,l2_regularization=1.,random_state=2071)
                out[~tr]=est.fit(a[tr],y[tr]).predict(a[~tr])
            else:
                raise KeyError(mode)
        assert np.isfinite(out).all()
        pred[record.spec]=out
    z=pd.DataFrame(pred)
    z['truth']=y
    z['ref']=x.ref
    z['chr_n']=x.chr_n
    z.to_parquet(SCR/f'{mode}_{target}.parquet',index=False)
    print(mode,target,len(pred),'models',len(z),flush=True)


def combine():
    tests=table(TAB/'transfer_tests.tsv')
    x=pd.read_parquet(SCR/'x.parquet')
    scores=[]
    blocks=[]
    out=[]
    for mode in ('ridge','tree'):
        for y,tests_y in tests.groupby('target'):
            p=pd.read_parquet(SCR/f'{mode}_{y}.parquet')
            assert p.ref.equals(x.ref) and p.chr_n.equals(x.chr_n) and p.truth.equals(x[y])
            out.append(p.assign(target=y,method=mode))
            ch=p.chr_n.to_numpy()
            def bychr(a):return np.bincount(ch,weights=a,minlength=20)[1:]
            denom=bychr((p.truth-p.truth.mean())**2)
            for _,r in tests_y.iterrows():
                error=[bychr((p.truth-p[col])**2) for col in (r.lower,r.upper)]
                diff=error[0]-error[1]
                gain=diff.sum()/denom.sum()
                omit=(diff.sum()-diff)/(denom.sum()-denom)
                half=2.100922*np.sqrt(18.)*omit.std()
                q=[r2_score(p.truth,p[k]) for k in (r.lower,r.upper)]
                np.testing.assert_allclose(q[1]-q[0],gain,atol=1.e-12)
                keys=[mode,y,r.model,r.block,r.position]
                scores.append([*keys,*q,gain,gain-half,gain+half,int(sum(diff>0))])
                for k in range(19):
                    blocks.append([*keys,k+1,denom[k],error[0][k],error[1][k]])
    cols=['method','target','model','block','position']
    s=pd.DataFrame(scores,columns=cols+['before','after','delta','genome_lo','genome_hi','wins'])
    assert len(s)==len(tests)*2 and not s.duplicated(cols).any()
    s.to_csv(TAB/'transfer_scores.tsv',sep='\t',index=False)
    pd.DataFrame(blocks,columns=cols+['chr_n','sst','sse_low','sse_high']).to_csv(
        TAB/'transfer_errors.tsv.gz',sep='\t',index=False)
    pd.concat(out,ignore_index=True).to_parquet(TAB/'transfer_predictions.parquet',compression='zstd',index=False)
    print(s.query("position in ['all','same_minus_others']").pivot(
        index=['method','model','position','block'],columns='target',values='delta').round(4).to_string())
    print('All model and chromosome counts verified.')


def start(cmd):
    subprocess.run([sys.executable,'-u',__file__,*cmd],check=True)


if __name__=='__main__':
    if len(sys.argv)==1:
        SCR.mkdir(exist_ok=True)
        prepare()
        jobs=[(model,f'batch{j}_{k}') for j in (1,2) for k in BANDS for model in ('tree','ridge')]
        with ThreadPoolExecutor(6) as pool:
            list(pool.map(start,jobs))
        combine()
    elif sys.argv[1]=='combine':
        combine()
    else:
        run(*sys.argv[1:])
