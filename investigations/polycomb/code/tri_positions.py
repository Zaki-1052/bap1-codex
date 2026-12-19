# investigations/polycomb/code/tri_positions.py
"""Integrate three adult histone assays over exactly the coding and internal-block masks."""
import numpy as np
import pandas as pd

from helpers import AUTO,S,TAB,hash_file,read,write,tracknames,find_overlaps,counts
from measure import get_signal,binned_average,fetch
from side_response import K36_ALL

K36_TRI=[k for group in ['ctrl','mut'] for k in tracknames('k36me3',group)]
K27_TRI=[k for group in ['ctrl','mut'] for k in tracknames('me3',group)]
TRACKS=[*K36_ALL,*K36_TRI,*K27_TRI]


def integrate(units,parts,id_key,width,signal):
    idx=pd.Index(units[id_key]).get_indexer(parts[id_key])
    assert np.min(idx)>=0 and np.unique(idx).size==len(units)
    length=(parts.end-parts.start).to_numpy()
    np.testing.assert_array_equal(np.bincount(idx,weights=length),units[width])
    np.testing.assert_array_equal(units.chrom.to_numpy()[idx],parts.chrom)
    sums=np.zeros((len(units),len(TRACKS)))
    np.add.at(sums,idx,signal)
    data=sums/units[width].to_numpy()[:,None]
    assert np.isfinite(data).all() and np.min(data)>-1.e-8
    return pd.DataFrame(data,columns=TRACKS)


def record_inputs(files):
    rows=[]
    for f in files:
        rows.append(dict(file=f.name,path=str(f),bytes=f.stat().st_size,sha256=hash_file(f)))
    write(pd.DataFrame(rows),TAB/'tri_positions_inputs.tsv')


def positions():
    assert len(TRACKS)==32 and len(set(TRACKS))==32
    ids=read(TAB/'k36_metadata.tsv')
    order=ids[ids.mark.eq('H3K36me3')].sort_values(['condition','rep'])
    assert order.track.tolist()==K36_TRI
    names=read(TAB/'plot_best.tsv')
    names=names[names.mark.eq('me3')].sort_values(['condition','sheet_rep'])
    assert names['plot'].tolist()==[K27_TRI[i] for i in [1,0,2,3,5,4,6,7]]
    genes=read(TAB/'coding_methyl_forms.tsv.gz')
    region=read(TAB/'coding_segments.tsv.gz')
    region=region[(region.scope=='coding')&region.id.isin(genes.id)].reset_index(drop=True)
    blocks=read(TAB/'me1_blocks_positions.tsv.gz')
    parts=read(TAB/'me1_blocks_parts.tsv.gz')
    assert genes.id.is_unique and blocks.block.is_unique and len(genes)==17936
    assert (counts(parts,parts)==1).all() and (counts(region,region)==1).all()
    allparts=pd.concat([region[['chrom','start','end']],parts[['chrom','start','end']]],ignore_index=True)
    values=np.zeros((len(allparts),len(TRACKS)),dtype='f8')
    checks=[]
    for c,t in allparts.groupby('chrom').indices.items():
        a=allparts.start.to_numpy()[t]
        b=allparts.end.to_numpy()[t]
        assert np.all(b>a)
        # Recompute representative partial-bin integrals directly without
        # chromosome prefix sums, including very small retained segments.
        selected=np.unique(np.r_[np.argmin(b-a),np.argmax(b-a),np.linspace(0,len(a)-1,11,dtype=int)])
        for j,key in enumerate(TRACKS):
            v=get_signal(c,key)
            y=binned_average(v,a,b)*(b-a)
            diff=[]
            for pos in selected:
                left=a[pos];right=b[pos]
                idx=np.arange(left//50,(right-1)//50+1)
                weights=np.minimum(right,(idx+1)*50)-np.maximum(left,idx*50)
                assert weights.sum()==right-left
                raw=weights@v[idx].astype(float)
                diff.append(abs(raw-y[pos]))
                np.testing.assert_allclose(y[pos],raw,rtol=1.e-6,atol=1.e-5)
            checks.append(dict(chrom=c,track=key,n=len(y),checked=len(selected),max_difference=max(diff)))
            values[t,j]=y
        print(c,len(t),'retained segments',flush=True)
    assert set(allparts.chrom)==set(AUTO)
    g=integrate(genes,region,'id','retained_bp',values[:len(region)])
    b=integrate(blocks,parts,'block','bp',values[len(region):])
    # The previous K36me2 reductions were calculated separately.
    refgenes=read(TAB/'me1_predictor_basis.tsv.gz')
    assert refgenes.id.equals(genes.id)
    np.testing.assert_allclose(g[K36_ALL],refgenes[K36_ALL],atol=1.e-8)
    np.testing.assert_allclose(b[K36_ALL],blocks[K36_ALL],atol=1.e-8)
    original=fetch('genes','body',columns=['ensembl',*TRACKS]).set_index('ensembl').loc[genes.id]
    ok=genes.retained_bp.eq(genes.gene_bp).to_numpy()
    known=original.to_numpy()[ok]
    measured=g.to_numpy()[ok]
    np.testing.assert_allclose(known,measured,rtol=4.e-6,atol=5.e-7)
    print('Reference agreement',np.sum(ok),len(TRACKS),np.max(abs(known-measured)),flush=True)
    peaks=read(TAB/'marker_same_threshold.bed.tsv.gz')
    hits=peaks[peaks.mark.eq('adult')]
    assert set(hits.group)=={'ctrl','mut'}
    tag=read(TAB/'within_influence_peaks.tsv.gz')
    assert tag.block.equals(blocks.block)
    for p,intervals,ids,key in [(g,region,genes,'id'),(b,parts,blocks,'block')]:
        index=pd.Index(ids[key]).get_indexer(intervals[key])
        for group in ['ctrl','mut']:
            touch=counts(intervals,hits[hits.group.eq(group)])>0
            p['ever_'+group]=np.bincount(index,weights=touch,minlength=len(p))>0
        p['ever']=p.ever_ctrl|p.ever_mut
    np.testing.assert_array_equal(b.ever,tag.adult_ever)
    for name,cols,m in [('genes',genes[['id','chrom','retained_bp']],g),('blocks',blocks[['id','chrom','block','bp']],b)]:
        out=pd.concat([cols,m],axis=1)
        assert out.columns.is_unique
        write(out,TAB/f'tri_positions_{name}.tsv.gz')
        print('Measured',name,len(out),'peaks in either',out.ever.sum(),flush=True)
    audit=pd.DataFrame(checks)
    assert len(audit)==19*len(TRACKS)
    write(audit,TAB/'tri_positions_checks.tsv')
    record_inputs([S/(k+'.h5') for k in TRACKS]+[TAB/k for k in ['coding_methyl_forms.tsv.gz','coding_segments.tsv.gz',
       'me1_blocks_positions.tsv.gz','me1_blocks_parts.tsv.gz','k36_metadata.tsv','plot_best.tsv',
       'marker_same_threshold.bed.tsv.gz','specificity_empirical.tsv']])
    print('Validated direct integrals',audit.checked.sum(),'maximum error',audit.max_difference.max())


def measurements(table):
    raw=table[K36_TRI].to_numpy().reshape(len(table),2,6)
    reference=table[K27_TRI].to_numpy().reshape(len(table),2,4)
    calibration=read(TAB/'specificity_empirical.tsv')
    calibration=calibration[calibration.mark.eq('k36me3')]
    for kind in ['intact','A','B']:
        if kind=='intact':
            current=raw.copy()
        else:
            j=['A','B'].index(kind)
            scale=calibration[calibration.half.eq(j)].set_index('track').loc[K36_TRI,'upper'].to_numpy().reshape(2,6)
            assert np.all(scale>0)
            proxy=reference[:,:,2*j:2*j+2].mean(axis=2)
            current=raw-.30*proxy[:,:,None]*scale[None,:,:]
        signed=np.sign(current)*np.log2(1.+np.abs(current))
        assert np.isfinite(signed).all()
        yield kind,signed.reshape(len(table),12)


if __name__=='__main__':
    positions()
