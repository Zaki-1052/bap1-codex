# investigations/valleys/activation_check.py
"""Verify recorded raw counts and enumerate genomic co-occurrence of the H3K4me3 and ATAC shifts."""
from common import *

TAB=Path(__file__).resolve().parent/'results'


def run():
    z=read(TAB/'fragments_base.tsv')
    assert len(z)==53 and (z.unique==z.short+z.nucleosomal+z.long).all() and z['sample'].is_unique
    assert (z.unique>0).all() and (z.unique<=z.q30).all() and (z.q30<=z.proper).all()
    print(z.groupby(['assay','gt']).unique.agg(['size','min','max']).to_string())
    w=pd.read_parquet(TAB/'chromatin_per_peak.parquet',use_threads=False)
    stats=[]
    for (group,e,l),a in w.groupby(['group','early','late']):
        for qc in ['q30','unique']:
            for width in ['core','near']:
                for method in ['rate','flank']:
                    for field in ['change','min_gap']:
                        def high(name):
                            return a[f'{qc}_{name}_late_{width}_{method}_{field}'].values>1.e-6
                        k=high('H3K4me3')
                        t=high('ATAC')
                        r=high('H3K27me3')
                        ac=high('H3K27ac')
                        both=k&t
                        stats.append(dict(group=group,early=e,late=l,filter=qc,width=width,kind=method,stat=field,
                              n=len(a),K4=k.sum(),ATAC=t.sum(),both=both.sum(),both_DNA_down5=(both&(a.DNA.values< -5)).sum(),
                              both_me3=(both&r).sum(),both_ac_me3=(both&r&ac).sum()))
    v=pd.DataFrame(stats)
    write(v,TAB/'k4_atac.tsv')
    print(v.query("filter=='unique' and width=='near' and kind=='rate' and stat=='change'").to_string(index=False))


if __name__=='__main__':run()
