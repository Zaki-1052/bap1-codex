# investigations/discordance/code/cac_balance.py
"""Post hoc common-response test on active elements after a critique."""
from balance import *
from estimate import finish,panel

def run_comparison():
    r,ok,s,_=load()
    reg=r.loc[ok.main]
    sel=s.loc[s.ref.isin(reg.index)&s['group'].isin(GROUPS)]
    m=assay_meta()
    mark={z:input_marks(z,reg.index,m) for z in MAIN}
    dna={z:dna_table(z).loc[reg.index] for z in MAIN}
    rows=[]
    check=[]
    feature={}
    # Use sufficiently broad bands, with a separate match over baseline levels.
    for z in ['core','mid','outer']:
        c=dna[z].CAC_ctrl
        d=dna[z].CAC_mut-c
        feature[z+'_base']=c
        feature[z+'_base2']=c**2
        feature[z+'_delta']=d
        feature[z+'_delta2']=d**2
    values=pd.DataFrame(feature,index=reg.index)
    ref=pd.read_parquet(TAB/'balance_checks.parquet').query("mask=='main' & spec=='group' & model=='control'")
    for fold in [0,1]:
        base=static(reg,mark,dna,fold)
        for i,a in enumerate(rotations(m).itertuples()):
            start,probe=data_design(a,mark,dna,reg)
            terms=pd.concat([base,start],axis=1)
            sub=sel[sel.split.eq(a.split)].set_index('ref')
            gg=sub.group.to_numpy()
            for label,k in [('baseline',[f for f in values if 'base' in f]),('response',list(values))]:
                cov=pd.concat([terms,values[k]],axis=1)
                weights,err,steps=equalize(cov.loc[sub.index].to_numpy('f8'),gg)
                for g in GROUPS:
                    ix=gg==g
                    ww=weights[ix]
                    pts=sub.index[ix]
                    info=dict(model=label,rot=i,fold=fold,group=g,mask='main',spec='group')
                    rows.append(pd.DataFrame(dict(**info,row=pts,w=ww)))
                    check.append(dict(**info,n=len(pts),ess=1/(ww@ww),max_weight=ww.max(),worst=err.max(),
                                      **dict(zip(probe,ww@probe.loc[pts].to_numpy()))))
    w=pd.concat(rows,ignore_index=True)
    checks=pd.DataFrame(check)
    w.to_parquet(TAB/'cac_weights.parquet',index=False,compression='zstd')
    write(checks,TAB/'cac_balance.tsv.gz')
    results=finish(panel(r,w,False,MAIN))
    write(results,TAB/'cac_balanced_effects.tsv.gz')
    q=pd.concat([results,read(TAB/'effects.tsv.gz').query("mask=='main' and spec=='group' and model=='control'")])
    s=q[(q.zone.isin(['core','mid','outer']))&q.outcome.isin(['adult_T','adult_share','CAC','CAC_ctrl'])&q.comparison.isin(['U_vs_neither','both_vs_A','A_vs_neither','both_vs_U'])]
    print(s.pivot(index=['comparison','zone','model'],columns='outcome',values='effect').round(3).to_string())
    print(pd.concat([ref,checks]).groupby(['model','group'])[['ess','mid_ub_D','mid_ac_D','core_ub_D','core_ac_D']].mean().round(3))
    print(checks.groupby(['model','group'])[['ess','max_weight','worst']].agg(['min','max']).round(3))
if __name__=='__main__':run_comparison()
