# investigations/polycomb/code/cross_verify.py
"""Recompute group contrasts from tables of per-library signals. Report coverage and fitting stability."""
import numpy as np
import pandas as pd

from cross_groups import LABELS
from cross_outcomes import ORDER
from helpers import TAB, HERE, read,write


def run():
    comparisons=[];data=[];quality=[];splitinfo=[]
    for name in LABELS:
        prefix=TAB/('cross_'+name)
        def source(suffix):
            return read(prefix.with_name(prefix.name+'_'+suffix))
        signals=source('samples.tsv.gz')
        effects=source('effects.tsv')
        qc=source('support.tsv')
        initial=source('positions.tsv.gz')
        moments=source('means.tsv.gz')
        missing=source('unsupported.tsv')
        assert qc.converged.all() and qc.max_smd.max()<1e-6
        if name=='primary':
            before=read(HERE/'earlier/cross_first/cross_primary_weights.tsv.gz')
            after=source('weights.tsv.gz')
            assert before[['definition','method','landmark']].equals(after[['definition','method','landmark']])
            delta=np.abs(before[ORDER]-after[ORDER]).to_numpy().max()
            print('maximum weight change after numerical refinement',delta)
            assert delta<1.e-7
        for (scheme,fit),q in qc.groupby(['definition','method']):
            step=q.shape[0]
            availability=36 if scheme=='split' else 1
            assert len(missing[(missing.method==fit)&(missing.definition==scheme)])+step==availability
            a=q[q.n_terms>0]
            gradient=a.final_gradient.max() if step and len(a) else 0.
            quality.append(dict(panel=name,definition=scheme,model=fit,accepted=step,expected=availability,
              n=int(len(initial)),higher=int(initial.positive.sum()),comparison=int((~initial.positive).sum()),
              n_arms=q.n.iat[0],min_ess=q.minimum_ess.min(),max_weight=q.maximum_weight.max(),
              bfgs_refinements=a.bfgs_success.eq(False).sum(),max_refined_gradient=gradient,
              max_smd=q.max_smd.max(),**{f'arm{j}_avg':q['n'+str(j)].mean() for j in range(4)}))
            m=moments[(moments.method==fit)&(moments.definition==scheme)]
            for term,z in m.groupby('variable'):
                splitinfo.append(dict(panel=name,definition=scheme,model=fit,term=term,
                    **{k:z[k].mean() for k in [*ORDER,'k_contrast_low','k_contrast_high','cross']},
                    cross_min=z.cross.min(),cross_max=z.cross.max()))
        for k,s in signals.groupby(['definition','fit','mode','scale']):
            frame=effects[(effects.definition==k[0])&(effects.fit==k[1])&(effects['mode']==k[2])&(effects.scale==k[3])]
            assert len(frame)==3
            table=frame.set_index('contrast')
            raw=s[ORDER].to_numpy()
            if k[3]=='ratio':
                raw=np.log2(raw)
            d=pd.DataFrame(raw,columns=ORDER).assign(stage=s.stage.to_numpy(),condition=s.condition.to_numpy())
            e=d.groupby(['stage','condition'])[ORDER].mean()
            means=[]
            for stage in ['P12','adult']:
                y=(e.loc[(stage,'mut')]-e.loc[(stage,'ctrl')]).to_numpy()
                low=y[1]-y[0]
                high=y[3]-y[2]
                means.append([low,high,high-low])
                data.append(dict(panel=name,definition=k[0],fit=k[1],mode=k[2],scale=k[3],stage=stage,
                    **dict(zip(ORDER,y,strict=True)),lower_ub=low,higher_ub=high,interaction=high-low))
            obs=np.array(means)
            answer=table.loc[['lower_ub','higher_ub','interaction'],['early','adult','interaction']].to_numpy()
            np.testing.assert_allclose(answer,np.column_stack([obs.T,obs[1]-obs[0]]),atol=1e-9)
            if k[1]=='matched' and k[2]==('map30' if LABELS[name]=='ub' else 'plot'):
                comparisons.append(frame)
    comp=pd.concat(comparisons,ignore_index=True)
    meta=pd.DataFrame(quality)
    library=pd.DataFrame(data)
    mean=pd.DataFrame(splitinfo)
    write(meta,TAB/'cross_quality.tsv')
    write(library,TAB/'cross_group_changes.tsv')
    write(mean,TAB/'cross_group_summaries.tsv')
    write(comp,TAB/'cross_direct.tsv')
    chosen=comp[comp.scale.eq('ratio')&comp.contrast.eq('interaction')]
    print(chosen[['panel','definition','splits','early','early_low','early_high','adult','adult_low',
         'adult_high','adult_chr_low','adult_chr_high','interaction','low','high']].round(4).to_string(index=False))
    for tag in ['ratio','relative_level']:
        x=library[(library.fit=='matched')&(library.scale==tag)&(library['mode']=='map30')&
           (library.panel=='primary')&(library.definition=='split')]
        print(x.round(4).to_string(index=False))


if __name__=='__main__':
    run()
