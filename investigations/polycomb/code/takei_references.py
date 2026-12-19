# investigations/polycomb/code/takei_references.py
"""Distinguish intensity, input and spatial scale in the normal granule reference comparisons."""
import numpy as np
import pandas as pd
import pyBigWig
from scipy import stats

from helpers import AUTO, LENGTHS, R, TAB, W, hash_file, read, write
from regional_grid import PUBLIC, harmonic
from takei_association import supported, load_profile
from takei_tiles import SAMPLE

MILESTONES={4:'P10',8:'P14',14:'P20'}
LABELS={'H3K27me3':'me3','H3K27ac':'ac','H3K36me2':'k36me2','H3K36me3':'k36me3','H3K9me3':'k9'}


def zhao(d):
    # The 200-kb comparisons require 200 clean tiles and all eight DNA probes.
    # This allows exact off-grid BigWig means to be checked against chromosome-wide bins.
    info=read(R/'investigations/nuclear/results/external_marks.tsv').set_index('file')
    result={}
    inputs=[]
    for t,key in MILESTONES.items():
        path=W/'downloads/nuclear'/f'GSE339012_H3K27ac_IVEd{t}_ctrl.bigwig'
        expected=info.loc[path.name]
        assert hash_file(path)==expected.sha256
        out=np.empty(len(d))
        ntests=0
        with pyBigWig.open(str(path)) as source:
            for chrom,i in d.groupby('chrom').indices.items():
                size=LENGTHS[chrom]
                assert source.chroms(chrom)==size
                n=size//200000
                means=source.stats(chrom,0,n*200000,nBins=n,exact=True)
                start=d.start.to_numpy()[i]
                assert (start%200000==0).all()
                out[i]=np.asarray(means,dtype='f8')[start//200000]
                for j in [0,len(i)//2,len(i)-1]:
                    a=int(start[j])
                    direct=source.stats(chrom,a,a+200000,exact=True)[0]
                    np.testing.assert_allclose(out[i[j]],direct,rtol=1e-6)
                    ntests+=1
        assert np.isfinite(out).all() and out.min()>=0
        result[key]=out
        inputs.append(dict(file=path,stage=key,uri=expected.uri,sha256=expected.sha256,tests=ntests))
        print(key,len(out),'verified',ntests,flush=True)
    write(pd.DataFrame(inputs),TAB/'takei_zhao_sources.tsv')
    return result


def require_summary(x,names,meta):
    groups=meta.groupby(['mark','stage'])
    values={}
    qc=[]
    for (mark,age),g in groups:
        a=x[:,[names.index(r.ip) for r in g.itertuples()]]
        b=x[:,[names.index(r.input_gsm) for r in g.itertuples()]]
        def grouped(u):
            if mark=='H3K27me3':
                assert g.input_gsm.iat[0]==g.input_gsm.iat[1]
                return np.column_stack([u[:,:2].mean(axis=1),u[:,2:]])
            return u
        values[mark,age,'IP']=grouped(a).mean(axis=1)
        values[mark,age,'input']=grouped(b).mean(axis=1)
        values[mark,age,'adjusted']=grouped(a-b).mean(axis=1)
        for j,r in enumerate(g.itertuples()):
            qc.append(dict(mark=mark,stage=age,ip=r.ip,control=r.input_gsm,
                           correlation=stats.spearmanr(a[:,j],b[:,j]).statistic))
    return values,pd.DataFrame(qc)


def statistics():
    complete=supported(load_profile('median'))
    d=complete[complete.clean_tiles.eq(200)].reset_index(drop=True)
    assert d.end.sub(d.start).eq(200000).all() and d.complete.all()
    print('fully measured regions',len(d))
    measurements=pd.read_parquet(SAMPLE,use_threads=False).set_index('bin_id').loc[d.bin_id]
    cells=harmonic()
    names=pd.unique(cells[['ip','input_gsm']].to_numpy().ravel()).tolist()
    centers=read(TAB/'regional_reference.tsv').pivot(index='chrom',columns='gsm',values='median')
    scale=centers.loc[d.chrom,names].to_numpy()
    values,checks=require_summary(np.log2(measurements[names].to_numpy()/scale+.1),names,cells)
    for (mark,age,source),y in values.items():
        if source!='adjusted':
            continue
        term=age if mark=='H3K27me3' else age+'_'+{'H3K27ac':'ac','H3K9me3':'k9','H3K36me2':'k36','H3K36me3':'k36tri'}[mark]
        np.testing.assert_allclose(y,d[term],atol=1e-8)
    original=measurements[names].to_numpy()
    # Peak-sensitive regional descriptors based on the public 1 kb measurements,
    # independently reconstructing every stored regional mean on the way.
    tiles={}
    for k,f in enumerate(names):
        z=np.empty((len(d),200))
        with np.load(PUBLIC/(f+'.npz')) as genome:
            for chrom,i in d.groupby('chrom').indices.items():
                seq=genome[chrom]
                begin=d.start.to_numpy()[i]//1000
                z[i]=seq[begin[:,None]+np.arange(200)]
        np.testing.assert_allclose(z.mean(axis=1),original[:,k],rtol=1e-5,atol=1e-8)
        tiles[f]=z
    out=zhao(d)
    for mark in ['H3K27ac','H3K27me3']:
        for age in sorted(set(cells.loc[cells.mark.eq(mark),'stage'])):
            g=cells[(cells.mark==mark)&(cells.stage==age)]
            records=[]
            for r in g.itertuples():
                a=tiles[r.ip]/scale[:,names.index(r.ip),None]
                b=tiles[r.input_gsm]/scale[:,names.index(r.input_gsm),None]
                enrichment=np.log2((a+.1)/(b+.1))
                pairs=dict(IP_top=np.mean(np.partition(a,190,axis=1)[:,190:],axis=1),
                           adjusted_top=np.mean(np.partition(enrichment,190,axis=1)[:,190:],axis=1),
                           mean_log_adjusted=enrichment.mean(axis=1))
                records.append(pairs)
            for key in records[0]:
                x=np.column_stack([row[key] for row in records])
                if mark=='H3K27me3':
                    x=np.column_stack([x[:,:2].mean(axis=1),x[:,2:]])
                values[mark,age,key]=x.mean(axis=1)
    del tiles
    rows=[]
    for (mark,age,kind),v in values.items():
        studies={'Granule_IF':d['Granule_'+mark].to_numpy(),
                 'Purkinje_IF':d['Purkinje_'+mark].to_numpy(),
                 'GC':d.gc.to_numpy(),'mask':d.hidden.to_numpy(),'control_PC':d.pc_c.to_numpy()}
        if mark!='H3K9me3':
            studies.update(lab_control=d[LABELS[mark]+'_c'].to_numpy())
        if mark=='H3K27ac':
            studies.update({'Zhao_'+key:y for key,y in out.items()})
        for compare,target in studies.items():
            r=stats.spearmanr(v,target).statistic
            rows.append(dict(mark=mark,age=age,source=kind,comparison=compare,n=len(v),rho=r))
    for key,x in out.items():
        for name,z in [('lab_control',d.ac_c),('Granule_IF',d.Granule_H3K27ac),('control_RNA',d.rna_c)]:
            rows.append(dict(mark='H3K27ac',age=key,source='Zhao',comparison=name,n=len(x),
                             rho=stats.spearmanr(x,z).statistic))
    results=pd.DataFrame(rows)
    assert np.isfinite(results.rho).all()
    print(results[results.comparison.isin(['Granule_IF','lab_control','Zhao_P20'])].pivot(
        index=['mark','age','source'],columns='comparison',values='rho').round(3).to_string())
    write(results,TAB/'takei_reference_agreement.tsv')
    write(checks,TAB/'takei_reference_input.tsv')
    trace=pd.DataFrame({'bin_id':d.bin_id,**{'Zhao_'+k:y for k,y in out.items()},
                        **{'_'.join(k):y for k,y in values.items()}})
    write(trace,TAB/'takei_reference_values.tsv.gz')


if __name__=='__main__':
    statistics()
