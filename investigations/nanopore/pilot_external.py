# investigations/nanopore/pilot_external.py
"""Read only prespecified chromosomes 1–4 for technical and hypothesis diagnostics before the full summaries."""
from data import np,pd,read,write,TAB,KEEP,LABELS
from moments import IDENT,METRICS
from summarize import fit,OUTCOMES


def main():
    frames=[]
    for c in ['chr1','chr2','chr3','chr4']:
        source=KEEP/'moments/core'/c
        with np.load(source.with_suffix('.npz')) as f:
            assert f['metrics'].tolist()==METRICS and f['labels'].tolist()==LABELS
            values={k:f[k] for k in f if k not in ['labels','metrics']}
        meta=read(source.with_suffix('.tsv'),dtype={'split':str})
        if not frames:
            index=meta[IDENT]
            total={k:np.zeros_like(z) for k,z in values.items()}
        assert index.equals(meta[IDENT])
        for k,z in values.items():total[k]+=z
        frames.append(meta)
    reports=[]
    for (kind,version),ix in meta.groupby(['kind','version']).indices.items():
        rows=meta.iloc[ix]
        params,coefs,_=fit({k:z[ix,None] for k,z in total.items()},kind,version)
        for j,record in enumerate(rows.itertuples()):
            for model,pred in [('common','TM'),('common','A'),('formation','E1'),('level','mean'),('marginal','TM')]:
                out=coefs[j,0,params.index((model,pred))]
                result=dict(version=version,kind=kind,group=record.group,sample=record.sample,split=record.split,
                            model=model,pred=pred,**dict(zip(OUTCOMES,out)))
                if version!='positive':del result['share']
                if record.sample in ['adult_control','P12_control','adult_mutant','P12_mutant']:
                    for field in ['failed','different','deleted','no_call','min_H','max_H']:del result[field]
                else:del result['untyped']
                reports.append(result)
    d=pd.DataFrame(reports)
    write(d,TAB/'pilot.tsv.gz')
    q=d[(d['sample'].isin(['CBM2','CBM3','adult_control']))&d['group'].isin(['stable','gain','loss','all','gain_both','gain_ac_loss','loss_ac_loss'])]
    print(q[(q['model']=='common')&(q.pred=='TM')].groupby(['version','kind','sample','group'])[
        ['T','M','H','amount','composition','share_weighted','share','failed','valid']].mean().round(3).to_string())
    print(q[(q['model']=='common')&(q.pred=='A')&(q.version=='primary')].groupby(['kind','sample','group'])[
        ['T','M','H','amount','composition','share_weighted','failed','valid']].mean().round(3).to_string())


if __name__=='__main__':
    main()
