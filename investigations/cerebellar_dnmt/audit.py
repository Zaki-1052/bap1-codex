# investigations/cerebellar_dnmt/audit.py
"""Reconcile the report's numerical tables with the exported results."""
import re
from study import *

ORDER=['all','stable','loss','gain','gain_KR','gain_Aclow','gain_neither_noac','loss_Aclow']


def main():
    text=(HERE/'README.md').read_text()
    rows=[x.split('|')[2:-1] for x in text.splitlines() if x.startswith('| ')]
    assert len(rows)==25
    library=read(OUT/'effects.tsv.gz').query("mode=='observed' and metric=='T'").set_index(['group','sample'])
    counts=read(OUT/'support.tsv.gz').query("mode=='observed' and screen==11").set_index(['group','sample'])
    sizes=read(OUT/'eligible.tsv').query("screen==11").set_index('group')
    for j,g in enumerate(ORDER):
        cells=rows[j+1]
        obs=list(map(float,cells[:4]))+list(map(float,re.findall(r'-?\d+\.\d+',cells[4].replace('−','-'))))
        means=[library.at[(g,k),'value'] for k in LIBS[:4]]
        compare=library.loc[(g,'difference'),['value','lo','hi']].tolist()
        np.testing.assert_allclose(obs,means+compare,atol=.005,rtol=0)
        denoms=[int(k.replace(',','')) for k in rows[j+10]]
        expected=[sizes.at[g,k] for k in ['windows','exact']]+[counts.at[(g,k),'dyads'] for k in LIBS[:4]]
        assert denoms==expected
        print(g,obs,denoms)
    estimates=read(OUT/'effects.tsv.gz').query("group=='gain'").set_index(['mode','sample','metric'])
    support=read(OUT/'support.tsv.gz').query("group=='gain' and mode=='paired'")
    for j,name in enumerate(LIBS[:4]+['difference',LIBS[4]]):
        n,paired,centered=rows[j+19]
        if name!='difference':
            a=support[support['sample']==name].dyads
            assert [int(k.replace(',','')) for k in n.split('–')]==[a.min(),a.max()]
        for cell,key in [(paired,('paired',name,'A')),(centered,('He',name,'A_centered'))]:
            if not cell.strip():continue
            values=list(map(float,re.findall(r'-?\d+\.\d+',cell.replace('−','-'))))
            expected=estimates.loc[key,['value','lo','hi']].tolist()
            np.testing.assert_allclose(values,expected[:len(values)],atol=.005,rtol=0)
        print('checked paired and centered',name)
    filter_text=(HERE/'filter.md').read_text()
    rows=[x.split('|')[2:-1] for x in filter_text.splitlines() if x.startswith('| ')]
    effects=read(OUT/'raw_effects.tsv.gz').query("group=='gain'").set_index(['filter','mode','sample','metric'])
    coverage=read(OUT/'release_overlap.tsv').query("filter=='none'").set_index('sample')
    source=read(OUT/'raw_qc.tsv').query("filter==3").sort_values('run')
    impact=read(OUT/'filter_impact.tsv')
    for j,label in enumerate(['none','run3','any3','any1']):
        cells=rows[j+1]
        observed=list(map(float,cells[:4]))+list(map(float,re.findall(r'-?\d+\.\d+',' '.join(cells[4:]).replace('−','-'))))
        target=[effects.at[(label,'observed',name,'T'),'value'] for name in LIBS[:4]]
        for mode,metric in [('observed','T'),('He','A_net')]:
            target.extend(effects.loc[(label,mode,'difference',metric),['value','lo','hi']].tolist())
        np.testing.assert_allclose(observed,target,atol=.005,rtol=0)
        bound=impact.query("group=='gain' and filter==@label").groupby('screen').bound_pp.sum()/2
        if label!='none':
            shift=effects.at[(label+'_minus_none','observed','difference','T'),'value']
            assert abs(shift)<=bound.mean()
        print('checked raw effect',label,'bounds',bound.to_dict())
    for j,name in enumerate(LIBS[:4]):
        values=list(map(int,re.findall(r'\d+',' '.join(rows[6+j]).replace(',',''))))
        truth=source.iloc[j][['pairs','distinct','fragments']].tolist()
        truth.extend(coverage.loc[name,['shared','raw','agree','unit_both']].tolist())
        assert values==truth
        print('checked raw coverage',name)
    for file in HERE.glob('*.md'):
        links=re.findall(r'\]\(([^)]+)\)',file.read_text())
        missing=[k for k in links if not k.startswith('https://') and not (HERE/k.split('#')[0]).exists()]
        print(file.name,len(links),'links, missing',missing)
        assert not missing
    for name in ['check','extract','measure','balance','figure','conditional','raw_sources','raw_map','raw_summary']:
        assert '\nexit 0\n' in (HERE/'logs'/(name+'.log')).read_text()
    print('all stage logs have successful exits')


if __name__=='__main__':main()
