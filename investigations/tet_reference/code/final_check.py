# investigations/tet_reference/code/final_check.py
"""Cross-check the reported recomputations, active links and retained inventory."""
from grid import *
import ast,subprocess,re
def main():
    files=[]
    for dest in [W/'downloads/tet_reference',K]:
        for p in sorted(dest.rglob('*')):
            if p.is_file():files.append(dict(file=str(p),bytes=p.stat().st_size))
    write(pd.DataFrame(files),O/'retained_files.tsv')
    print('Retained',len(files),sum(a['bytes'] for a in files))
    for f in (T/'code').glob('*.py'):ast.parse(f.read_text())
    for f in (T/'code').glob('*.sh'):subprocess.run(['bash','-n',f],check=True)
    links=[]
    for md in T.glob('*.md'):
        for link in re.findall(r'\]\(([^)]+)\)',md.read_text()):
            if not link.startswith('http'):
                links.append((md,link))
                assert (T/link).exists(),(md,link)
    print('Local report links',len(links))
    a=read(O/'history_balance.tsv.gz').query("term=='difference' and correction=='none' and window=='spatial'").copy()
    a['source']=a.control.radd('pc_vs_')
    b=read(O/'history_primary_effects.tsv')
    m=a.merge(b,on=['mode','late','other','source','mark'],validate='one_to_one')
    err=(m.value-m.difference).abs().max()
    print('History pooled-weight and direct arithmetic contrasts',len(m),err)
    assert len(m)==432 and err<1e-9
    x=read(O/'direct_checks.tsv')
    assert len(x)==24 and x.error.max()<1e-6
    q=read(O/'quality_support.tsv.gz').query("weight=='region' and selection=='retained' and signal in ['q20_h','q20_m','q20_s']")
    s=read(O/'same_regions_both.tsv.gz')
    s['window']=s.window.replace({'gene':'body'})
    s['support']=s.support.replace({'matched6':'six'})
    q=q.assign(term=q.signal.str.replace('q20','raw',regex=False))
    merged=q.merge(s,on=['mode','group','window','support','term'],validate='one_to_one')
    err=(merged.estimate_x-merged.estimate_y).abs().max()
    print('Repeated Q20 aggregation',len(merged),err)
    assert len(merged)>100 and err<1e-6
    total=read(O/'full_support.tsv').query("mate==1").spots.sum()
    assert total==1013558894
    print('Spots',total)
    s=read(O/'spike_both_rates.tsv').query("key=='all' and state=='5hmC'")
    assert len(s)==6 and s[s.assay=='BS'].rate.min()>.85 and s[s.assay=='Ox'].rate.max()<.15
    q=read(O/'technical_both.tsv.gz')
    t=read(O/'technical_plot.tsv')
    rows=t.merge(q,on=['mode','support','layer','weight','group','window','signal'],validate='one_to_one')
    assert len(t)==len(rows)==20
    for col in ['estimate','lo','hi','n','regions']:
        assert np.allclose(rows[col+'_x'],rows[col+'_y'],atol=1e-9,rtol=0)
    print('Technical figure entries',len(t))
if __name__=='__main__':main()
