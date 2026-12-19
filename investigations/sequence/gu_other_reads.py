# investigations/sequence/gu_other_reads.py
"""Download the other technical measurements, disjoint from SRR16892995 and SRR13360092."""
from gu_prefix import *

if __name__=='__main__':
    t=roster()
    tasks=t[~t.run.isin(['SRR16892995','SRR13360092'])]
    assert len(tasks)==28
    assert shutil.disk_usage(CACHE).free-PREFIX*len(tasks)>62*2**30
    order={'3a1KO':0,'WT':1,'3a1dN':2,'3a2KO':3}
    v=tasks.assign(priority=tasks.genotype.map(order)).sort_values(['rep','priority','material','mate'],ascending=[True,True,False,True])
    with ThreadPoolExecutor(3) as pool:
        output=list(pool.map(get,v.itertuples()))
    write(pd.DataFrame(output),TAB/'gu_prefix_rest.tsv')
