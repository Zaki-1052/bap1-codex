# investigations/nuclear/timing_absolute.py
"""Record the two developmental trajectories underlying the difference of genotype effects."""
from trajectory import *

def test_age(x,condition):
    # Equal sex balance across ages. The test contrasts separate cohorts and technical batches.
    e=x[(x.stage=='P12')&(x.condition==condition)]['value'].to_numpy(float)
    a=x[(x.stage=='adult')&(x.condition==condition)]['value'].to_numpy(float)
    assert len(e)==len(a)==4
    return test(np.r_[e,a],np.r_[np.zeros(4),np.ones(4)])

def main():
    rows=[]
    for panel in DATASETS:
        vals=read(TAB/f'{panel}_timing_libraries.tsv.gz')
        data=vals.query("regime=='ctrl8_0.15' and score=='timing' and stratified_by=='ctrl8' and method=='mean'")
        for k,d in data.groupby('mark'):
            z=d.set_index('track').loc[META.sample_id].reset_index()
            assert z.condition.tolist()==META.condition.tolist() and z.stage.tolist()==META.stage.tolist()
            for key,col in [('earlier','avg_low'),('later','avg_high'),('later_minus_earlier','contrast')]:
                cur=dict(panel=panel,history=key,metric=k,n=int(z.iloc[0].n_low) if key=='earlier' else
                         (int(z.iloc[0].n_high) if key=='later' else int(z.iloc[0].n_high+z.iloc[0].n_low)))
                x=z.assign(value=z[col])
                for gt in ['control','mutant']:
                    record=test_age(x,gt)
                    rows.append(dict(**cur,contrast=gt+'_dev',**record))
                for name,stats in dna_effect(x.value.to_numpy(float)):
                    rows.append(dict(**cur,contrast=name,**stats))
    a=pd.DataFrame(rows).rename(columns={'wt':'reference','mut':'comparison'})
    write(a,TAB/'timing_absolute.tsv')
    print(a.query("panel=='lineage' and metric in ('core_sum','core_mc','core_hmc')")[['history','metric','contrast','delta','lo','hi']].round(3).to_string(index=False))
if __name__=='__main__':main()
