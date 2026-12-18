# investigations/long_genes/balance_split.py
"""Balance starting states without reusing the same reads to measure a response."""
from signatures import *

ADULT=['enh','gene','enh_gene','PC1','ac','atac','ub','exons','mc','hmc','total','share']
COVARS=['enh','PC1','ac','atac','ub','exons','mc','hmc']
TESTED=EXPRESSION+NORMAL
RUNS=24
SEED=1073


def train_columns(a):
    # Corresponding number defines two balanced subsets, not a claim of animal pairing.
    numbers=[]
    if a.name=='exons':
        annotations=read(RNA/'public_rnaseq_biology.tsv').set_index('accession')
        m=annotations.loc[a.labels]
        assert m.stage.eq('adult').all()
        assert m.condition.eq('mut').to_list()==list(a.genotype.astype(bool))
        numbers=[int(name[-1]) for name in m.public_name]
        m=m.assign(number=numbers)
        assert m.groupby('number').age_days.nunique().eq(1).all()
        assert m.groupby('number').sex.nunique().eq(1).all()
    elif a.name in ['mc','hmc','total','share']:
        labels=qc_samples().set_index('sample_id').loc[a.labels]
        numbers=pd.factorize(labels.sex+'_'+labels.batch.astype(str))[0]+1
    else:
        numbers=[int(s[-1]) for s in a.labels]
    assert sorted(numbers)==sorted(list(range(1,len(a.labels)//2+1))*2)
    return np.array(numbers)


def rotate(t,a):
    rng=np.random.default_rng(SEED)
    q={k:a['adult_'+k] for k in ADULT}
    columns={k:train_columns(s) for k,s in q.items()}
    left=t.main&t.panel.eq('Brd')
    right=t.main&t.panel.eq('Etv')
    results=[]
    support_rows=[]
    details=[]
    assignments=[]
    weight_table=t[['gid','panel']].copy()
    base=entropy(t[TESTED].to_numpy(float),left,right)
    for run in range(RUNS):
        # Hi-C and both DNA modifications must share the partition.
        partitions={}
        obs={}
        baseline={}
        for k,s in q.items():
            counts=len(s.labels)//2
            key=('hic' if k in ['enh','gene','enh_gene','PC1'] else
                 'cg' if k in ['mc','hmc','total','share'] else k)
            if key not in partitions:
                partitions[key]=rng.choice(np.arange(1,counts+1),size=max(1,counts//2),replace=False)
            train=np.isin(columns[k],partitions[key])
            ctrl=s.genotype==0
            baseline[k]=s.matrix[:,train&ctrl].mean(axis=1)
            x=s.matrix[:,~train&~ctrl].mean(axis=1)
            y=s.matrix[:,~train&ctrl].mean(axis=1)
            obs[k]=x-y
            for name,c,b in zip(s.labels,train,ctrl):
                assignments.append([run,k,name,'baseline' if c and b else 'omit' if c else 'control' if b else 'case'])
        design=t[TESTED].astype(float).copy()
        for key in COVARS:design['control_'+key]=baseline[key]
        w=entropy(design.to_numpy(),left,right)
        meta=support(w)
        support_rows.append(dict(run=run,**meta))
        weight_table['rotation_'+str(run)]=w
        keep=w!=0
        std=design.loc[keep].std(ddof=0)
        balance=w[keep]@design.loc[keep].to_numpy()/std.to_numpy()
        assert np.max(np.abs(balance))<1e-6
        for k in ADULT:
            s=q[k]
            y0=s.matrix[:,s.genotype==0]
            train=np.isin(columns[k][s.genotype==0],partitions['hic' if k in ['enh','gene','enh_gene','PC1'] else
                                       'cg' if k in ['mc','hmc','total','share'] else k])
            held=y0[:,~train].mean(axis=1)
            for label,v in [('external',base),('plus_lab',w)]:
                pos=v[keep]>0
                p=v[keep][pos]@obs[k][keep][pos]
                n=-v[keep][~pos]@obs[k][keep][~pos]
                dy=v[keep]@obs[k][keep]
                assert np.isclose(p-n,dy)
                details.append([run,label,k,p,n,dy,v[keep]@baseline[k][keep],v[keep]@held[keep]])
    raw=pd.DataFrame(details,columns=['run','adjustment','measure','left','right','effect','baseline_train','baseline_test'])
    agg=raw.groupby(['measure','adjustment'],as_index=False).agg(mean=('effect','mean'),sd=('effect','std'),
                      low=('effect','min'),high=('effect','max'),start=('baseline_train','mean'),check=('baseline_test','mean'))
    print(pd.DataFrame(support_rows).describe().round(3).to_string())
    print(agg.round(4).to_string(index=False))
    return {'rotation_results':raw,'rotation_summary':agg,'rotation_support':pd.DataFrame(support_rows),'rotation_weights':weight_table,
            'rotation_samples':pd.DataFrame(assignments,columns=['run','measure','sample','role'])}


def conditional(t,a):
    # Cross-sectional molecular responses may be downstream or noisy. Balance
    # on them only to ask which measurements share the separation.
    left=t.main&t.panel.eq('Brd')
    right=t.main&t.panel.eq('Etv')
    designs={}
    specs={
       'external':[],
       'lab_ub_ac_initial':['adult_ub_base','adult_ac_base'],
       'early':['early_ub_base','early_ac_base','early_exons_base','early_PC1_base','early_mc_base','early_hmc_base'],
       'early_RNA':['early_exons_diff'],
       'early_CG':['early_total_diff','early_share_diff'],
       'early_PC1':['early_PC1_diff'],
       'adult_ub':['adult_ub_diff'],
       'adult_ac':['adult_ac_diff'],
       'adult_PC1':['adult_PC1_diff'],
       'adult_RNA':['adult_exons_diff'],
       'adult_ub_ac':['adult_ub_diff','adult_ac_diff'],
       'adult_ub_PC1':['adult_ub_diff','adult_PC1_diff'],
       'adult_ub_ac_RNA':['adult_ub_diff','adult_ac_diff','adult_exons_diff'],
       'adult_ub_ac_PC1_RNA':['adult_ub_diff','adult_ac_diff','adult_PC1_diff','adult_exons_diff']}
    for name,extra in specs.items():
        design=t[TESTED+extra].to_numpy(float)
        designs[name]=entropy(design,left,right)
        print(name,support(designs[name]),flush=True)
    d,_=score(t,a,designs,only=ADULT)
    print(d.query("age=='adult'").pivot(index='design',columns='metric',values='estimate').round(3).to_string())
    d['balanced']=d.design.map(lambda s:','.join(specs[s]))
    weights=pd.concat([t[['gid','panel']],pd.DataFrame(designs)],axis=1)
    return {'joint_measurements':d,'joint_weights':weights}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['lab100','lab25'])
    args=p.parse_args()
    t,a=assemble(args.tag)
    for func in [rotate,conditional]:
        for key,frame in func(t,a).items():
            name=f'{args.tag}_{key}.tsv'+('.gz' if len(frame)>100 else '')
            write(frame,TAB/name,float_format='%.10g')
