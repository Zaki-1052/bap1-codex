# investigations/acquisition/balance_age.py
"""Balance normal DNA levels and trajectory magnitudes using the discovery controls only."""
from trajectory import *

ARMS=['gain','loss','stable']
KEEP_FIELDS=['screen_early','screen_adult','screen','abs_screen','midpoint','screen_hmc','early_hmc',
             'n','nref','gc','visible','hmc_adult_ctrl','hmc_adult_mut','hmc_normal','hmc_mut_age',
             'hmc_adult','hmc_interaction','mc_adult','mc_interaction','total_P12_ctrl','total_adult_ctrl','total_adult_mut',
             'total_P12','total_adult','total_normal','total_mut_age','total_interaction',
             'P12_F','P12_M','adult_F','adult_M','int_F','int_M','adult_down5','adult_up5','ring_gain','ub_gain',
             'atac_gain','atac_loss','ring_tested','ub_tested']
SPECS={
    'unweighted':[],
    'span':['abs_screen'],
    'midpoint':['abs_screen','midpoint'],
    'reversed':['abs_screen','midpoint','CG'],
    'early':['abs_screen','screen_early'],
    'adult':['abs_screen','screen_adult'],
    'adult_state':['abs_screen','screen_adult','screen_hmc'],
    'adult_cg':['abs_screen','screen_adult','screen_hmc','CG'],
    'adult_sequence':['abs_screen','screen_adult','screen_hmc','CG','GC','mask'],
    'adult_fine':['span_fine','adult_fine','hmc_fine'],
    'three_arms':['screen_adult','screen_hmc','CG'],
    'three_fine':['adult_fine','hmc_fine','CG'],
}


def data(x,e,a):
    design,held=age_indices(e,a)
    z=values(x,e,a)
    z['screen_hmc']=x[[f'hmc{j}' for j in design[2:]]].mean(axis=1)
    z['early_hmc']=x[[f'hmc{j}' for j in design[:2]]].mean(axis=1)
    z['midpoint']=(z.screen_early+z.screen_adult)/2
    z['abs_screen']=z.screen.abs()
    for field in KEEP_FIELDS:
        if field not in z:z[field]=x[field]
    z['CG']=np.digitize(x.n,[6,8,10,15,25,50])
    z['GC']=x.gc//40
    z['mask']=np.digitize(x.visible,[250,400,500])
    return z


def bins(z,names):
    slots=[]
    fine={'span_fine':'abs_screen','adult_fine':'screen_adult','hmc_fine':'screen_hmc'}
    for f in names:
        if f in ['CG','GC','mask']:slot=z[f].to_numpy(dtype=int)
        elif f in fine:slot=(z[fine[f]].to_numpy()//2.5).astype(int)
        else:slot=(z[f].to_numpy()//5).astype(int)
        assert slot.min()>=0 and slot.max()<64
        slots.append(slot)
    if not slots:return np.zeros(len(z),int)
    code=np.zeros(len(z),dtype=np.int64)
    for q in slots:code=code*64+q
    return np.unique(code,return_inverse=True)[1]


def weighted(data,arm,key,chrom,num,bare):
    """Each arm contributes the same total weight to every occupied stratum."""
    n=len(key)
    scale=num*(key.max()+1)
    label=key*num+arm
    valid=chrom>=0
    counts=np.bincount(label,minlength=scale).reshape(-1,num)
    keep=(counts.min(axis=1)>0)[key]
    idx=np.flatnonzero(keep)
    key=key[idx];arm=arm[idx];label=label[idx];chrom=chrom[idx];data=data[idx]
    assert len(idx)>0
    assert np.all(valid) and np.isfinite(data).all()
    obs=np.zeros((20,num,data.shape[1]))
    metrics=[]
    omitted=np.arange(-1,19)
    order=[np.flatnonzero(arm==j) for j in range(num)]
    for j,drop in enumerate(omitted):
        use=chrom!=drop
        n=np.bincount(label[use],minlength=scale).reshape(-1,num)
        mass=n.min(axis=1)
        # In the unstratified fit the weights are constant within an arm.
        weight=mass[key].astype(float)/np.maximum(1,n[key,arm])*use
        assert mass.sum()>0
        for i,rows in enumerate(order):
            w=weight[rows]/mass.sum()
            assert np.isclose(w.sum(),1.)
            if j==0 or drop==0:
                np.testing.assert_allclose(np.bincount(key[rows],weights=w,minlength=len(mass)),mass/mass.sum(),atol=1e-8)
            obs[j,i]=w@data[rows]
            if j==0:
                metrics.append(dict(arm=ARMS[i],matched=int((w>0).sum()),before=int(bare[i]),
                           mass=int(mass.sum()),strata=int((mass>0).sum()),ess=1/(w@w),max_weight=w.max()))
    return obs,metrics


def calculate(x,e,a):
    designs={}
    results=[]
    screen,_=age_indices(e,a)
    s=x[[f'total{j}' for j in screen]].to_numpy(float)
    delta=s[:,2:].mean(1)-s[:,:2].mean(1)
    labels=np.select([delta>=20,delta<=-20,np.abs(delta)<=5],[0,1,2],default=3)
    for num in [2,3]:
        take=labels<num
        arm=labels[take]
        starting=np.bincount(arm)
        sub=x[take].reset_index(drop=True)
        z=data(sub,e,a)
        np.testing.assert_allclose(z.screen,delta[take],atol=2.e-6)
        chrom=pd.Categorical(sub.chrom,categories=AUTO).codes
        matrix=z[KEEP_FIELDS].to_numpy(float)
        for name,fields in SPECS.items():
            if name.startswith('three')!=(num==3):continue
            t=monotonic()
            key=bins(z,fields)
            obs,support=weighted(matrix,arm,key,chrom,num,starting)
            results.extend([dict(early=e,late=a,model=name,**q) for q in support])
            for i in range(num):
                designs[name,ARMS[i],'']=obs[:,i]
                for k in range(i):
                    designs[name,ARMS[i],ARMS[k]]=obs[:,i]-obs[:,k]
            print(e,a,name,[q['mass'] for q in support],round(monotonic()-t,2),flush=True)
    return designs,results


def main():
    fields=columns()+['gc']
    x=pd.concat([load(c,fields).query('clean and n>=5') for c in AUTO],ignore_index=True)
    assert len(x)==read(TAB/'tiles.tsv').primary.sum()
    output=defaultdict(list)
    coverage=[];splits=[];all_rows=[]
    for e,a in FOLDS:
        design,q=calculate(x,e,a)
        coverage+=q
        for key,arr in design.items():
            output[key].append(arr)
            for j,c in enumerate(['none']+AUTO):
                splits.append(dict(model=key[0],arm=key[1],reference=key[2],early=e,late=a,omitted=c,
                                   **dict(zip(KEEP_FIELDS,arr[j]))))
    write(pd.DataFrame(splits),TAB/'balance_age_splits.tsv.gz',float_format='%.11g')
    write(pd.DataFrame(coverage),TAB/'balance_age_support.tsv',float_format='%.11g')
    for (model,arm,ref),v in output.items():
        all_rows+=record(dict(model=model,arm=arm,reference=ref),None,KEEP_FIELDS,v)
    z=pd.DataFrame(all_rows)
    write(z,TAB/'balance_age.tsv',float_format='%.11g')
    q=z.query("reference=='' and measure in ['screen_adult','screen_hmc','total_adult_ctrl','total_normal',"
              "'hmc_adult_ctrl','total_adult','total_interaction','mc_adult','hmc_adult','total_P12','n']")
    print(q.pivot(index=['model','arm'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':main()
