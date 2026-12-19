# reviews/strand_audit/reconcile.py
"""Deliberately reproduce primary direction/pilot_*.py estimands after the independent review."""
from collect import np,pd,D,K,A,check
from models import X,features,raw,load,fit,save
import gzip

primary=D/'direction/results'
def rows(chrom):
    with np.load(K/f'{chrom}.npz') as d:
        gain=d['change']>=20
        anygain=(gain.any(1)).repeat(d['n'])
        which=gain.repeat(d['n'],axis=0)[anygain]
        code=d['code'][anygain]
        off=d['off'][anygain]
        assert min(off)>=0
        counts=d['counts'][anygain].astype(float)
    depth=counts.sum(3)
    z=np.column_stack([np.ones(len(code)),raw[code],raw[off][:,[0,2]]])
    for i in range(4):
        for g in range(2):
            j=(i//2)*2+g
            ok=which[:,i]&(depth[:,j].min(1)>0)
            delta=100*(counts[ok,j,0,0]/depth[ok,j,0]-counts[ok,j,1,0]/depth[ok,j,1])
            yield z[ok].T@np.column_stack([z[ok],delta])

def main():
    grams=np.asarray([list(rows(c)) for c in A]).reshape(19,4,2,7,8)
    agg=grams.sum(0)
    beta=np.linalg.solve(agg[:,:,:,:7],agg[:,:,:,7:])[:,:,:,0]
    table=primary/'pilot_genotypes.tsv.gz'
    check(table)
    target=pd.read_table(table).query('mode=="both_strands" and group=="gain" and response=="pilot" and comparison=="all"')
    q=primary/'pilot_allocation.tsv.gz'
    check(q)
    logit=pd.read_table(q).query('sample=="mutant_minus_control" and group=="gain" and class_name=="log2_odds" and coverage=="all"')
    data=load()
    independent=pd.read_table('results/effects.tsv').query('group=="gain" and model=="joint"')
    report=[]
    for b in [1,2]:
        a=slice(2*b-2,2*b)
        pair=f'pair{b}'
        for i,k in enumerate(features):
            investigator=target.loc[(target.result==pair)&(target.metric==k),'value'].item()
            own=np.mean(beta[a,1,i+1]-beta[a,0,i+1])
            base=independent.loc[(independent.pair==b)&(independent.measurement=='both')&(independent.score==k),'estimate'].item()
            assert abs(investigator-own)<1e-7
            report.append(dict(pair=b,score=k,measure='pp',investigator=investigator,recreated=own,
                               independent_scaled=base/raw[:,i].std(),error=own-investigator))
        estimates=[]
        for j in [1,2]:
            block=data[f'{b}_gain{j}']
            q=[]
            for g in ['c','m']:
                plus=block[g+'both10'].sum(0)
                minus=block[g+'both01'].sum(0)
                q.append(fit(plus+minus,plus,'joint',True)/(np.log(2)*raw.std(0)))
            estimates.append(q[1]-q[0])
        for i,k in enumerate(features):
            original=logit.loc[(logit.summary==pair)&(logit.term==k),'value'].item()
            alternative=np.mean(estimates,axis=0)[i]
            base=independent.loc[(independent.pair==b)&(independent.measurement=='both_odds')&(independent.score==k),'estimate'].item()
            assert abs(original-alternative)<1e-7
            report.append(dict(pair=b,score=k,measure='log2_odds',investigator=original,recreated=alternative,
                               independent_scaled=base/(np.log(2)*raw[:,i].std()),error=alternative-original))
    save('reconciliation',report)
    print(pd.DataFrame(report))
if __name__=='__main__':main()
