# investigations/acquisition/age_reference.py
"""Do windows selected on 7- vs 79-week whole cerebellum predict the Bap1 response?"""
from validate_external import *

OUTCOMES=['W7','W79','W_age','T7','T79','T_age','train','P12','adult','interaction','control_age',
 'nonH_P12','hmc_P12','nonH_adult','hmc_adult','hmc_control_age','control_P12','control_adult','nref','dyads',
 'W7_a','W7_b','W79_a','W79_b','atac_gain','atac_loss','ring_gain','ub_gain']
PAIR_LABELS=[f'{tag}_{i}' for tag in ['adult_pair','young_pair'] for i in range(4)]


def chromosome(c,mode,records):
    ref=prepared(c,'tiles',mode,records)
    z=load(c,['start','clean','n','nref','atac_gain','atac_loss','ub_gain','ring_gain']).query('clean and n>=5')
    assert np.array_equal(ref.start,z.start)
    assert (ref.n<=z.n.to_numpy()).all()
    kept=ref.n.ge(5).to_numpy()
    t=ref[kept].reset_index(drop=True)
    v=z[kept].reset_index(drop=True)
    assert t.chrom.eq(c).all() and np.isfinite(t[PUBLIC+ALL_DNA].to_numpy()).all()
    # Precompute all distinct lab reference assignments and separate all-pool comparison.
    roles={}
    for e,a in [(0,0),*FOLDS]:
        if e==0:
            design=np.array([0,1,2,3,8,9,10,11])
            held=np.arange(16).reshape(4,4)
        else:design,held=age_indices(e,a)
        screen=t[[f'total{k}' for k in design]].to_numpy(float).reshape(len(t),2,-1).mean(2)
        core=t[[f'total{k}' for k in held.ravel()]].to_numpy(float).reshape(len(t),4,-1).mean(2)
        hmc=t[[f'hmc{k}' for k in held.ravel()]].to_numpy(float).reshape(len(t),4,-1).mean(2)
        early=core[:,1]-core[:,0]
        late=core[:,3]-core[:,2]
        h_early=hmc[:,1]-hmc[:,0];h_late=hmc[:,3]-hmc[:,2]
        vals=[early,late,late-early,core[:,2]-core[:,0],early-h_early,h_early,
              late-h_late,h_late,hmc[:,2]-hmc[:,0],core[:,0],core[:,2]]
        # M here is explicitly total - H, including the unresolved species.
        age=screen[:,1]-screen[:,0]
        flags={'all':np.ones(len(t),bool)} if not e else {
             'control_gain':age>=20,'control_loss':age<=-20,'control_stable':np.abs(age)<=5}
        roles[e,a]=(flags,np.column_stack(vals))
    metadata=v[['nref']].copy()
    metadata['dyads']=t.n
    metadata[['W7_a','W7_b','W79_a','W79_b']]=t[['W7_1','W7_2','W79_1','W79_2']]
    metadata[['atac_gain','atac_loss','ring_gain','ub_gain']]=v[['atac_gain','atac_loss','ring_gain','ub_gain']]
    for key,start in [('adult_pair',8),('young_pair',0)]:
        for j in range(4):metadata[f'{key}_{j}']=t[f'total{start+4+j}']-t[f'total{start+j}']
    desc=metadata.to_numpy(float)
    rows=[]
    for seven,old in FOLDS:
        select=(t[f'W79_{old}']-t[f'W7_{seven}']).to_numpy(dtype='f8')
        short=3-seven;late=3-old
        w7,w79,tab7,tab79=t[[f'W7_{short}',f'W79_{late}',f'T7_{short}',f'T79_{late}']].to_numpy(float).T
        reference=np.column_stack([w7,w79,w79-w7,tab7,tab79,tab79-tab7,select])
        policy={'reference_gain':select>=10,'reference_loss':select<=-10,
                'reference_stable':np.abs(select)<=3,'all':np.ones(len(t),bool)}
        for (e,a),(arms,signals) in roles.items():
            scores=np.column_stack([reference,signals,desc])
            if e!=0:scores=scores[:,:-8]  # Individual library results only in the unselected lab comparison.
            for name,p in arms.items():
                add={}
                if e==0:
                    for cutoff in [5,20,30]:
                        add[f'gain{cutoff}']=select>=cutoff
                        add[f'loss{cutoff}']=select<=-cutoff
                for candidate,q in {**policy,**add}.items():
                    mask=p&q
                    if not mask.any():continue
                    vals=scores[mask].sum(0)
                    record=dict(mode=mode,chrom=c,seven=seven,old=old,P12_ref=e,adult_ref=a,
                                arm=name,subset=candidate,n=int(mask.sum()))
                    labels=OUTCOMES if e else OUTCOMES+PAIR_LABELS
                    assert len(vals)==len(labels)
                    record.update(dict(zip(labels,vals)))
                    rows.append(record)
    return rows


def main():
    records=read(CHECK)
    chunks=[]
    for mode in ['he3','he5']:
        for c in AUTO:
            chunks.extend(chromosome(c,mode,records))
            print(mode,c,len(chunks),flush=True)
    d=pd.DataFrame(chunks)
    write(d,TAB/'public_age_by_chrom.tsv.gz',float_format='%.13g')
    groups=defaultdict(list);estimates=[];table_rows=[]
    header=['mode','arm','subset']
    for key,z in d.groupby(header+['seven','old','P12_ref','adult_ref']):
        x=z.set_index('chrom').reindex(AUTO,fill_value=0)
        s=OUTCOMES+PAIR_LABELS if key[1]=='all' else OUTCOMES
        totals=jack_sum(x[s].values)
        n=jack_sum(x[['n']].values)
        if n.min()==0:continue
        v=totals/n
        groups[key[:3]].append((key[3:],n[0,0],v,s))
        row=dict(zip(header+['seven','old','P12_ref','adult_ref'],key))
        row.update(dict(zip(s,v[0])))
        table_rows.append(dict(**row,n=n[0,0]))
    write(pd.DataFrame(table_rows),TAB/'public_age_splits.tsv.gz',float_format='%.10g')
    for key,records in groups.items():
        if len(records)!=(4 if key[1]=='all' else 16):continue
        subset={('', ''):np.stack([r[2] for r in records])}
        altkeys=[]
        if key[2]=='reference_loss':altkeys.extend([(key[0],key[1],v) for v in ['reference_gain','reference_stable']])
        if key[1]=='control_loss':altkeys.append((key[0],'control_gain',key[2]))
        for alt in altkeys:
            others=groups.get(alt,[])
            if len(others)!=len(records):continue
            assert all(a[0]==b[0] for a,b in zip(records,others))
            subset[alt[1:]]=np.stack([a[2]-b[2] for a,b in zip(records,others)])
        for (other_arm,other_subset),array in subset.items():
            n=[int(a[1]) for a in records]
            q=dict(**dict(zip(header,key)),ref_arm=other_arm,ref_group=other_subset,n_min=min(n),n_max=max(n))
            mean=array.mean(0)
            lo,hi=margins(mean)
            for j,field in enumerate(records[0][-1]):
                estimates.append(dict(**q,measure=field,value=mean[0,j],lo=lo[j],hi=hi[j],
                            smallest=array[:,0,j].min(),largest=array[:,0,j].max()))
    z=pd.DataFrame(estimates)
    write(z,TAB/'public_age.tsv.gz',float_format='%.10g')
    y=z.query("mode=='he3' and ref_arm=='' and measure in ['train','W_age','T_age','control_age','P12','adult',"
              "'hmc_adult','interaction'] and subset in ['reference_gain','reference_loss','reference_stable','all']")
    print(y.pivot(index=['arm','subset','n_min','n_max'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':main()
