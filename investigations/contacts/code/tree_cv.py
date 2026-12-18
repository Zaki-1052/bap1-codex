# investigations/contacts/code/tree_cv.py
"""Checkpointed rerun of the two nonlinear RNA sensitivity analyses."""
from common import *
from rna_adjust import inputs,sets,populations
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import r2_score
from scipy.stats import spearmanr
from prediction import compare
from concurrent.futures import ThreadPoolExecutor
import hashlib,re,time

HERE=CACHE/'tree'
HERE.mkdir(exist_ok=True)
OPTIONS=dict(max_iter=120,learning_rate=.075,l2_regularization=1.,max_leaf_nodes=20,min_samples_leaf=120,
             early_stopping=False,random_state=1171)
SCREEN=['base','base_P','base_RNA','base_RNA_P','base_RNA_P_noU','history_RNA','history_RNA_P']
def fit(q,models,block,target,label,outcome,model):
    x=q[models[model]].to_numpy(dtype=float)
    digest=hashlib.sha256(x.tobytes()+target.tobytes()+block.tobytes()+repr(OPTIONS).encode()).hexdigest()
    predictions=np.zeros(len(q))
    for hold in range(5):
        f=HERE/f'{label}_{outcome}_{model}_fold{hold}.npz'
        test=block==hold;train=~test
        if f.exists():
            with np.load(f) as data:
                assert str(data['digest'])==digest
                predictions[test]=data['prediction']
        else:
            estimator=HistGradientBoostingRegressor(**OPTIONS).fit(x[train],target[train])
            predictions[test]=estimator.predict(x[test])
            temp=Path(os.environ['TMPDIR'])/f.name
            np.savez(temp,digest=digest,prediction=predictions[test])
            temp.replace(f)
        print(time.strftime('%H:%M:%S'),'checked',label,outcome,model,hold)
    return predictions

def nonlinear(d,label):
    models,nest=sets(d)
    q,y=next((f,v) for name,f,v in populations(d) if name==label)
    block=q.chrom.str[3:].astype(int).to_numpy()%5
    rec=[];changes=[]
    old='trees_all' if label=='all' else 'trees_mask'
    recorded=ROOT/'logs'/f'rna_adjust-{old}.log'
    # The earlier console transcript is a verification aid, never a data input.
    if recorded.exists():
        prior=recorded.read_text()
    else:
        print('No previous run to compare against',recorded)
        prior=''
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs={}
        for outcome in ['fraction','total']:
            target=q[y[outcome]].to_numpy()
            for model in SCREEN:
                jobs[outcome,model]=pool.submit(fit,q,models,block,target,label,outcome,model)
        for outcome in ['fraction','total']:
            target=q[y[outcome]].to_numpy()
            est=q[['chrom','start']].assign(y=target)
            for model in SCREEN:
                predictions=jobs[outcome,model].result()
                est[model]=predictions
                score=r2_score(target,predictions)
                m=re.search(rf'^{label} {outcome} {model} ([0-9.-]+)$',prior,flags=re.M)
                if m:
                    assert abs(score-float(m.group(1)))<.000005001
                print(label,outcome,model,round(score,5),'matches prior' if m else 'complete')
                rec.append([label,outcome,model,len(q),score,spearmanr(target,predictions).statistic])
            gains,_=compare(est,[(a,b) for a,b in nest if a in SCREEN and b in SCREEN])
            changes.append(gains.assign(cohort=label,outcome=outcome))
    tsv(pd.DataFrame(rec,columns=['cohort','outcome','model','n','q2','rho']),f'rna_tree_{label}.tsv')
    tsv(pd.concat(changes),f'rna_tree_gains_{label}.tsv')
if __name__=='__main__':
    info()
    df=inputs()
    for cohort in ['all','no_ATAC']: nonlinear(df,cohort)
