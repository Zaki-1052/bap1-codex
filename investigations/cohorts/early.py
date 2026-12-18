# investigations/cohorts/early.py
"""Check manually transcribed pool assignments against the final lineup and available collection plans."""
from assignment import *
SRC.update({'F0BKH8XRV09':('C0A7T48DQL8','1784841700342099','P12 isolation plan 1'),
            'F0BKDBMSUMU':('C0A7T48DQL8','1784841700342099','P12 isolation plan 2'),
            'F0BUMJ4KRJ7':('C036QJ3CYPM','1788454118607669','P12 sequencing mixture')})

def elapsed(start,end):
    return (datetime.strptime(str(end),'%y%m%d')-datetime.strptime(str(start),'%y%m%d')).days

def main():
    d=read(HERE/'early_source.tsv')
    assert hash_file(HERE/'lineup.png')=='53c0f2bb7ee01069766434f723949f78584569ecb0272e4c21034fe951e15cc6'
    assert len(d)==24 and d.mouse_label.is_unique and (d.groupby('pool').size()==3).all()
    print('transcription',hash_file(HERE/'early_source.tsv'))
    d['days_dates']=[elapsed(a,b) for a,b in zip(d.DOB,d.dissection)]
    d['age_label']='P12'
    d['sample_id']='evoC-Bap1-P12-'+d.pool.str.replace('_','-',regex=False)
    labs=qc_samples().query("stage=='P12'")
    assert set(d.sample_id)==set(labs.sample_id)
    d=d.merge(labs[['sample_id','sex','condition']],on='sample_id',validate='many_to_one')
    assert all(r.mouse_label.split()[:2]==r.pool.split('_')[:2] for r in d.itertuples())
    assert all(r.sex[0]==r.mouse_label.split()[1].lower() and
               r.condition=={'ctrl':'control','mut':'mutant'}[r.mouse_label.split()[0]] for r in d.itertuples())
    names=sheet('F0BUMJ4KRJ7',rows=15)
    records=names.loc[7:14,3].to_dict()
    keys={v.removeprefix('260825 evoC Bap1 P12 ').replace(' ','_'):j for j,v in records.items()}
    assert set(keys)==set(d.pool)
    d['mix_row']=d.pool.map(keys)
    d['checked_plan']=''
    for label,n in [('F0BKH8XRV09',10),('F0BKDBMSUMU',12)]:
        plan=sheet(label,rows=n)
        day=int(plan.loc[3,3])
        flag=d.dissection==day
        for row in d.loc[flag].itertuples():
            ref=plan[plan[6]==row.mouse_label]
            assert len(ref)==1 and ref[5].item()==f'Bap1-Math1-{row.cage_suffix}' and int(ref[9].item())==row.DOB
        d.loc[flag,'checked_plan']=label
    write(d,TAB/'P12_evoC.tsv')
    write(pd.DataFrame(FILES.values()),TAB/'early_files.tsv')
    print(d.groupby(['sample_id','days_dates']).size().to_string())
    print(pd.crosstab(d.dissection,d['sample_id']).to_string())
    print('independent date checks',d.checked_plan.ne('').sum())
    a=read(TAB/'k36_to_pools.tsv')
    a['interval_days']=[elapsed(v.replace('-','')[2:],260221) for v in a.dob]
    print('DOB to isolation sheet date')
    print(a.groupby(['mark','sample','interval_days']).size().to_string())
    write(a[['track','tag','sex','condition','dob','interval_days']],TAB/'K36_age_intervals.tsv')
if __name__=='__main__':main()
