# investigations/evoc_strands/chemistry.py
"""Test the fixed orientation model and decompose strand effects on identical CpGs."""
from verify import *
from sides import raw_sets, analytic, matrix, TERMS, PAIRS, SPLITS, t
from collections import defaultdict

GROUPS=['gain','stable','loss','gain_KR','gain_Aclow','gain_neither_noac','background']
SUPPORT=['each1','all1','all3','within1','within3','each3']
FIELDS=['T','M','H','untyped','M_minus_halfT','M_minus_H','depth','uncalled_fraction']
TERMS_OUT=TERMS+['mean']
EFFECTS=['P12_ctrl','P12_mut','adult_ctrl','adult_mut','P12','adult','normal','mut_age','interaction']
PER_GROUP=['E1F','E1M','E2F','E2M']


def assignments(libraries):
    for split in SPLITS:
        e,a=map(int,split)
        design,held=age_indices(e,a)
        for j,sex in enumerate('FM'):
            ids=held[:,j]
            p=libraries.iloc[ids]
            assert p.stage.tolist()==['P12','P12','adult','adult']
            assert p.condition.tolist()==['control','mutant']*2 and p.sex.str[0].str.upper().eq(sex).all()
            assert p.batch.tolist()==[3,3,3-a,3-a]
            assert all(q.endswith(sex+'-'+str(3-e)) for q in p.sample_id.iloc[:2])
            assert not np.intersect1d(design,ids).size
            yield split,sex,ids


def areas(y,n,counts):
    # y is sites x 2 strands x 4 states in percentage points.
    # Keep uncalled total observations distinct from untyped modified ones.
    p=y[:,0]-y[:,1]
    uncalled=100*(1.-n/counts[:,:,4])
    q=np.column_stack([p,p[:,1]-.5*p[:,0],p[:,1]-p[:,2],
             np.log2(n[:,0]/n[:,1]),uncalled[:,0]-uncalled[:,1]])
    assert np.isfinite(q).all() and n.min()>0
    np.testing.assert_allclose(q[:,0],q[:,1:4].sum(1),atol=1.e-8)
    return q


def changes(b):
    assert b.shape[0]==4
    early=b[1]-b[0]
    late=b[3]-b[2]
    return np.stack([*b,early,late,b[2]-b[0],b[3]-b[1],late-early])


def estimate(frame,libraries,count):
    x=matrix(frame)
    chrom=frame.chrom.str[3:].astype('i4').to_numpy()
    y,n=percentages(count)
    both=n.min(-1)
    full=both.min(1)
    records={}
    observed=[]
    for screen,sex,ids in assignments(libraries):
        masks=raw_sets(frame,screen)
        held=both[:,ids].min(1)
        for group in GROUPS:
            for rule in SUPPORT:
                if group not in ['gain','loss','stable'] and rule not in ['each1','all1','within3']:continue
                fits=[]
                for j in ids:
                    axis=both[:,j] if rule.startswith('each') else held if rule.startswith('within') else full
                    sel=masks[group]&(axis>=int(rule[-1]))
                    use=np.flatnonzero(sel)
                    response=areas(y[use,j],n[use,j],count[use,j])
                    b=analytic(x[use],response,chrom[use],check=(group=='gain' and rule=='each1'))
                    np.testing.assert_allclose(b[:,:,0],b[:,:,1:4].sum(-1),atol=1.e-8)
                    fits.append(b)
                    row=dict(group=group,screen=screen,sex=sex,rule=rule,sample=libraries.at[j,'sample_id'],index=j,
                         available=len(use),eligible=int(masks[group].sum()),depth_min=int(n[use,j].min()),
                         depth_mean=n[use,j].mean(),depth_median=np.median(n[use,j]))
                    for h,field in enumerate(FIELDS):
                        observed.append(dict(**row,field=field,**dict(zip(TERMS_OUT,b[0,:,h]))))
                records[group,rule,screen,sex]=changes(np.stack(fits))
        print('done',screen,sex,ids,flush=True)
        if len(records)==len(GROUPS)*3+9:
            for field,vals in zip(FIELDS,records['gain','each1',screen,sex][:,0,1].T):
                print('first assignment A',field,dict(zip(EFFECTS,np.round(vals,4).tolist())),flush=True)
    write(pd.DataFrame(observed),OUTPUT/'measurements.tsv.gz',float_format='%.12g')
    return records


def assemble(records):
    grouped={}
    for (key,rule,screen,sex),e in records.items():
        grouped.setdefault((key,rule),{})[screen,sex]=e
    for first,second in [('gain','loss'),('gain','stable'),('gain_KR','gain_Aclow')]:
        for rule in SUPPORT:
            if (first,rule) in grouped and (second,rule) in grouped:
                grouped[first+'_minus_'+second,rule]={k:v-grouped[second,rule][k] for k,v in grouped[first,rule].items()}
    rows=[];store=[];index=[]
    for (group,rule),by in grouped.items():
        assert len(by)==8
        # Order of axes after stack: P12 suffix, adult batch, sex, effect, omitted
        # chromosome (0=none), fitted term, response. Designs overlap by plan.
        a=np.stack([by[s,k] for s in ['11','12','21','22'] for k in 'FM'])
        assert a.shape==(8,9,20,len(TERMS_OUT),len(FIELDS))
        g=a.reshape(2,2,2,*a.shape[1:])
        full=a.mean(0)
        spread=t.ppf(.975,18)*np.sqrt(18)*np.std(full[:,1:],axis=1)
        index.append(dict(group=group,rule=rule,index=len(store)));store.append(a)
        for i,contrast in enumerate(EFFECTS):
            assignments=a[:,i,0]
            pairs={}
            if contrast.startswith('P12') or contrast.startswith('adult'):
                rep=g[:,:,:,i,0].mean(axis=1 if contrast.startswith('P12') else 0)
                # Slice by the omitted suffix or batch, not the selection pair.
                pairs={sex+str(2-k):rep[k,j] for k in [0,1] for j,sex in enumerate('FM')}
                check=np.stack([pairs[k] for k in PAIRS])
                np.testing.assert_allclose(check.mean(0),full[i,0],atol=1.e-9)
                poolwidth=t.ppf(.975,3)*check.std(0,ddof=1)/2
            for j,term in enumerate(TERMS_OUT):
                for k,field in enumerate(FIELDS):
                    point=full[i,0,j,k];hw=spread[i,j,k]
                    sub=assignments[:,j,k]
                    row=dict(group=group,rule=rule,contrast=contrast,term=term,field=field,
                             value=point,lo=point-hw,hi=point+hw,screen_min=sub.min(),screen_max=sub.max(),
                             negatives=(sub<0).sum())
                    if pairs:
                        width=poolwidth[j,k]
                        row.update(**{key:pairs[key][j,k] for key in PAIRS},pool_lo=point-width,pool_hi=point+width)
                    rows.append(row)
    np.savez_compressed(OUTPUT/'chromosome_fits.npz',fits=np.stack(store),contrasts=EFFECTS,terms=TERMS_OUT,fields=FIELDS)
    write(pd.DataFrame(index),OUTPUT/'fit_index.tsv')
    summary=pd.DataFrame(rows)
    write(summary,OUTPUT/'estimates.tsv.gz',float_format='%.12g')
    return summary


if __name__=='__main__':
    summary=assemble(estimate(*extract()))
    q=summary.query("group=='gain' and term=='A' and field in ['T','H','M','M_minus_halfT','untyped'] and rule in ['each1','all1','all3']")
    print(q.pivot(index=['rule','field'],columns='contrast',values='value').round(4).to_string())
    print(q.query("contrast in ['P12','adult','interaction'] and rule=='each1'").round(4).to_string(index=False))
    print(summary.query("term=='A' and field=='T' and rule=='each1' and contrast=='adult'").round(4).to_string(index=False))
