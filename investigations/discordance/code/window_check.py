# investigations/discordance/code/window_check.py
"""Paired identities, prevalence and spatial support for the frozen-weight comparisons."""
from estimate import *
from common import overlap_mask

def differences(frame,ctrl,j):
    if j=='CAC':return (frame.CAC_mut-frame.CAC_ctrl).to_numpy()
    if j=='T5':
        return (frame[f'T5_{ctrl+4}']-frame[f'T5_{ctrl}']).to_numpy()
    if j=='pooled':
        return (100*frame[f'mod{ctrl+4}']/frame[f'cov{ctrl+4}']-100*frame[f'mod{ctrl}']/frame[f'cov{ctrl}']).to_numpy()
    return (frame[f'{j}{ctrl+4}']-frame[f'{j}{ctrl}']).to_numpy()

def alt_one(d,raw_cols,ok,record,w):
    key,group,assignment=record
    j=8+(1-int(assignment[2])+1)+2*int(assignment[3]=='M')
    # Assignment 1 is held adult batch 2. Assignment 2 is held adult batch 1.
    assert j==int(8+(assignment[2]=='1')+2*(assignment[3]=='M'))
    core,mid,outer=[d[z].loc[w.row] for z in ['core','mid','outer']]
    weights=w.weight.to_numpy()
    a=raw_cols.loc[w.row]
    obs=[]
    for marker in ['T','M','H','CAC','T5','pooled']:
        p,u,v=(differences(f,j,marker) for f in [core,mid,outer])
        valid=np.isfinite(p+u+v)
        tests={'main':valid}
        if marker in ['T','CAC']:
            tests.update(clean_visible=(core.readCG==core.nCG).to_numpy()&(core.readable>=400).to_numpy(),
                         high_depth=(core.nCG5>=3).to_numpy(),distal=a.distal.to_numpy(),
                         no_chr8=a.chr_n.ne(8).to_numpy(),few_peaks=a.active25.le(1).to_numpy(),
                         single_per_25kb=~a.duplicated(['chrom','bin25']).to_numpy(),
                         no_element=~a.touching.to_numpy())
        for name,mask in tests.items():
            if not mask.any():continue
            assert np.all(valid[mask])
            ww=weights[mask]
            q=ww/ww.sum()
            # Retain actual locus counts as well as reweighted proportions.
            flag={'lower_core':p<0,'positive_outer':v>0,'lower_core_higher_outer':(p<0)&(v>0),
                  'reverse':(p>0)&(v<0),'lower_core_higher_mid':(p<0)&(u>0),
                  'reverse_mid':(p>0)&(u<0),'strong':(p< -5)&(v>1),'strong_opposite':(p>5)&(v< -1),
                  'same_positive':(p>0)&(v>0),'same_negative':(p<0)&(v<0),
                  'lower_than_outer':p<v,'higher_than_outer':p>v,
                  'lower_by5':(p-v)< -5,'higher_by5':(p-v)>5}
            numbers={k:int(b[mask].sum()) for k,b in flag.items()}
            proportions={k+'_pct':100*np.sum(q*b[mask]) for k,b in flag.items()}
            obs.append(dict(comparison=key,group=group,assignment=assignment,metric=marker,subset=name,n=mask.sum(),
                            retained=ww.sum(),ess=1/(q@q),core=q@p[mask],mid=q@u[mask],outer=q@v[mask],
                            median_gap=np.median((p-v)[mask]),**numbers,**proportions))
    return obs

def main():
    r,ok,s,w=load()
    w=w[ok.loc[w.row,'windows'].to_numpy()].sort_values('row')
    d={z:dna_table(z) for z in ['core','mid','outer']}
    r['bin25']=r.center//25000
    r['touching']=overlap_mask(r,r[r.panel.eq('element')])
    rows=[]
    for keys,g in w.groupby(['comparison','group','assignment']):
        rows+=alt_one(d,r,ok,keys,g)
    t=pd.DataFrame(rows)
    write(t,TAB/'window_occurrence.tsv.gz')
    b=t[t.subset.eq('main')&t.metric.isin(['T','CAC'])].groupby(['comparison','group','metric'])
    print(b[['n','lower_core_higher_outer_pct','reverse_pct','strong_pct','strong_opposite_pct','lower_by5_pct','higher_by5_pct']].mean().round(2).to_string())
    m=t[t.group.eq('KR')&t.comparison.eq('raw_U')].groupby(['metric','subset'])[['n','retained','ess','core','mid','outer']].mean()
    print(m.round(3).to_string())
    # Freeze a display of all positions in the first screen. This shows both sexes'
    # held adult measurements, the associated group weights and untreated loci.
    a=w[w.assignment.str.startswith('w11')].pivot(index=['comparison','group','row'],columns='assignment',values='weight').reset_index()
    f=a.merge(r.drop(columns='row'),left_on='row',right_index=True,validate='many_to_one')
    for z,x in d.items():
        for j in [9,11]:
            y=x.loc[a.row]
            f[f'{z}_T{j}']=differences(y,j,'T')
            f[f'{z}_CAC']=differences(y,j,'CAC')
    # merge above must preserve order for index-aligned overlays
    assert np.array_equal(f.row,a.row)
    f['core']=.5*(f.core_T9+f.core_T11)
    f['outer']=.5*(f.outer_T9+f.outer_T11)
    f['cross']=(f.core<0)&(f.outer>0)
    f['reverse']=(f.core>0)&(f.outer<0)
    f['strict_cross']=(f.core< -5)&(f.outer>1)
    f['strict_reverse']=(f.core>5)&(f.outer< -1)
    f['both']=(f.core_T9<0)&(f.core_T11<0)&(f.outer_T9>0)&(f.outer_T11>0)
    f['both_reverse']=(f.core_T9>0)&(f.core_T11>0)&(f.outer_T9<0)&(f.outer_T11<0)
    f['CAC_cross']=(f.core_CAC<0)&(f.mid_CAC>0)
    f['CAC_reverse']=(f.core_CAC>0)&(f.mid_CAC<0)
    f['joint']=f.cross&f.CAC_cross
    f['joint_reverse']=f.reverse&f.CAC_reverse
    write(f,TAB/'first_screen.tsv.gz')
    g=f.dropna(subset=['w11F','w11M']).groupby(['comparison','group'])
    summary=g[['cross','reverse','strict_cross','strict_reverse','both','both_reverse','CAC_cross','CAC_reverse','joint','joint_reverse']].sum()
    summary['n']=g.size()
    summary['distinct_25kb']=g.apply(lambda y:len(y[['chrom','bin25']].drop_duplicates()),include_groups=False)
    print(summary.to_string())
    write(summary.reset_index(),TAB/'first_screen_counts.tsv')
if __name__=='__main__': main()
