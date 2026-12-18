# investigations/ring_dna/features.py
"""Add chromatin, sequence coverage and gene proximity to each panel, preserving assay-specific calls."""
from ring_counts import *
import pysam
from regions import distance_to_nearest

CONS=L/'workdir/Func_annotation_v2/subtracted_bedfiles/consensus'
BEDS={'ctrl_ac':CONS/'Epi/K27ac_ctrl.bed','mut_ac':CONS/'Epi/K27ac_mut.bed',
      'ctrl_me3':CONS/'Epi/K27me3_ctrl.bed','mut_me3':CONS/'Epi/K27me3_mut.bed',
      'young_ac':CONS/'P12/P12_K27ac_ctrl.bed','young_me3':CONS/'P12/P12_K27me3_ctrl.bed'}
PREFERENCE=['ub','me3','ac','k36me2','atac','ring','z','zac','zub','gst']
MASK=R/'investigations/masking/results'
C0=R/'investigations/fragments/results'


def dna_features(x,v,q,g):
    values={}
    for r,key in enumerate(['core','near','flank']):
        for i,age in enumerate(['P12','adult']):
            for j,mark in enumerate(FORMAT):
                ctrl=v[:,r,i*8:i*8+4,j]
                mut=v[:,r,i*8+4:i*8+8,j]
                for split in ['all','B1','B2']:
                    group=key+'_'+age+'_'+mark+'_'+split+'_'
                    ix={'all':[0,1,2,3],'B1':[0,2],'B2':[1,3]}[split]
                    values[group+'c']=ctrl[:,ix].mean(1)
                    values[group+'d']=(mut[:,ix]-ctrl[:,ix]).mean(1)
        z=g[:,r].reshape(len(x),4,2)
        for j,k in enumerate(GU_NAMES):
            values['Gu_'+key+'_'+k]=z[:,j].mean(1)
            values['Gu_'+key+'_'+k+'_r1']=z[:,j,0]
            values['Gu_'+key+'_'+k+'_r2']=z[:,j,1]
        values['Gu_'+key+'_delta_lab']=(q[:,r,12:,2]-q[:,r,8:12,2]).mean(1)
    return pd.DataFrame(values)


def ring_signal(x):
    """Use raw fragment rates for the additional pair separate from DiffBind's main 3+3 panel."""
    sources=read(TAB/'ring_fragments.tsv')
    assert len(sources)==8 and sources['sample'].is_unique
    answer={}
    qc=[]
    keys=x.panel+'_'+x.row.astype(str)
    for method in ['proper','q30','unique']:
        by={}
        for s in sources.itertuples():
            f=RAW/(s.sample+'.parquet')
            if method=='proper':assert hash_file(f)==s.dest
            z=pd.read_parquet(f,columns=['id',*[method+'_'+str(b) for b in (200,500,2000)]],use_threads=False)
            assert z.id.equals(keys)
            by[s.sample]=z.drop(columns='id').values*1.e6/getattr(s,method)
        raw=np.stack([by[t] for t in sources['sample']],axis=-1)
        for j,win in enumerate(['core','near','local']):
            for role,subset in sources.groupby('role'):
                key=f'{method}_{win}_{role}'
                c=raw[:,j,subset.index[subset.condition=='ctrl']]
                m=raw[:,j,subset.index[subset.condition=='mut']]
                assert c.shape==m.shape
                answer[key+'_c']=np.log2(c.mean(1)+.25)
                answer[key+'_d']=np.log2((m.mean(1)+.25)/(c.mean(1)+.25))
                answer[key+'_strict']=np.where(m.min(1)>c.max(1),1,np.where(m.max(1)<c.min(1),-1,0))
                for field,sel in x.groupby(['panel','direction']).indices.items():
                    q=np.array(sel)
                    qc.append(dict(method=method,window=win,role=role,panel=field[0],direction=field[1],
                        n=len(q),m=float(m[q].mean()),c=float(c[q].mean()),mean=answer[key+'_d'][q].mean(),
                        higher=int((answer[key+'_d'][q]>0).sum()),strictly_higher=int((answer[key+'_strict'][q]>0).sum())))
    write(pd.DataFrame(qc),TAB/'ring_raw_directions.tsv')
    return pd.DataFrame(answer)


def annotations(x):
    rows=[]
    r=x[['chrom','center']].assign(start=x.center,end=x.center+1)
    out={}
    for name,destination in BEDS.items():
        ref=bed(destination)
        out[name]=overlap_mask(r,ref)
        rows.append(dict(name=name,file=str(destination),width=len(ref),sha256=hash_file(destination)))
    write(pd.DataFrame(rows),TAB/'peak_sources.tsv')
    # Distances to a clean coding start are unsigned. A nearest gene is an annotation, not a target.
    genes=coordinates('genes')
    assert genes.gene_type.eq('protein_coding').all() and genes.ensembl.is_unique
    out['nearest_idx']=np.empty(len(r),dtype='i4')
    out['distance_island']=np.empty(len(r),dtype='i4')
    out['island_edge']=np.empty(len(r),dtype='i4')
    out['gc']=np.empty(len(r))
    out['cpg']=np.empty(len(r))
    cgi=coordinates('islands')
    cg=read(MASK/'sequence.tsv').set_index('chrom')
    with pysam.FastaFile(str(FA)) as db:
        for c,ix in x.groupby('chrom').indices.items():
            loc=x.center.to_numpy()[ix]
            ref=genes[genes.chrom.eq(c)].sort_values(['tss','gene_id'])
            t=ref.tss.to_numpy()
            j=np.searchsorted(t,loc)
            left=np.maximum(0,j-1);right=np.minimum(len(t)-1,j)
            k=np.where(abs(loc-t[left])<=abs(loc-t[right]),left,right)
            out['nearest_idx'][ix]=ref.index.to_numpy()[k]
            ys=cgi.loc[cgi.chrom.eq(c)]
            edges=np.sort(np.r_[ys.start,ys.end-1])
            a=np.searchsorted(edges,loc)
            dist=np.minimum(abs(loc-edges[np.maximum(a-1,0)]),abs(loc-edges[np.minimum(len(edges)-1,a)]))
            out['island_edge'][ix]=dist
            out['distance_island'][ix]=np.where(overlaps(loc,loc+1,ys.start,ys.end),0,dist)
            seq=db.fetch(c).upper().encode()
            assert hashlib.sha256(seq).hexdigest()==cg.loc[c,'sha_full']
            for j,p in zip(ix,loc):
                window=seq[p-500:p+501]
                out['gc'][j]=(window.count(b'G')+window.count(b'C'))/len(window)
                out['cpg'][j]=seq[p-500:p+502].count(b'CG')
    nearest=genes.loc[out.pop('nearest_idx')].reset_index(drop=True)
    np.testing.assert_array_equal(abs(nearest.tss-x.center),x.tss_dist_coding)
    y=pd.DataFrame(out)
    return pd.concat([y,nearest[['gene_id','name','ensembl','clean','strand','tss']].add_prefix('nearest_')],axis=1)


def signal(x,window):
    t=tracks()
    good=(t.mark.isin(PREFERENCE)&t.stage.eq('adult'))|(t.mark.isin(['ub','me3','ac'])&t.stage.eq('P12'))
    t=t[good & t.role.eq('primary')].reset_index(drop=True)
    values=[]
    for name in PANELS:
        ids=x[x.panel.eq(name)]
        d=fetch(name,window,columns=['chrom','center','row','nref',*t.track]).set_index('row').loc[ids.row]
        for k in ['chrom','center']:np.testing.assert_array_equal(d[k],ids[k])
        values.append(d.reset_index(drop=True))
    sig=pd.concat(values,ignore_index=True)
    np.testing.assert_array_equal(sig.center,x.center)
    code=window+'_'
    scores={code+'nref':sig.nref}
    for (age,mark),ac in t.groupby(['stage','mark']):
        view=sig[ac.track]
        assert np.isfinite(view).all().all()
        c=view.loc[:,ac[ac.condition.eq('ctrl')].track].to_numpy(float)
        k=view.loc[:,ac[ac.condition.eq('mut')].track].to_numpy(float)
        assert c.shape==k.shape and c.shape[1]>=3
        key=code+age+'_'+mark+'_'
        scores[key+'c']=np.log2(c+1).mean(1)
        scores[key+'d']=np.log2(k+1).mean(1)-scores[key+'c']
        scores[key+'r']=np.log2((k.mean(1)+.25)/(c.mean(1)+.25))
        if age=='P12' or mark in ['ac','ub','atac','me3']:
            # Withhold the last numbered collection to assess a new ratio. The H2A/C identities
            # are independently checked with the public files in the raw study as they complete.
            for split,ind in enumerate([slice(None,-2),slice(-2,None)]):
                key2=key+str(split)+'_'
                scores[key2+'c']=np.log2(c[:,ind]+1).mean(1)
                scores[key2+'d']=np.log2(k[:,ind]+1).mean(1)-scores[key2+'c']
    return pd.DataFrame(scores)


def contexts(x):
    # The 19-autosome reference excludes ambiguous TSS distances outside the primary analysis.
    q=pd.read_parquet(MASK/'locus_mask.parquet',use_threads=False)
    z=q.query('source in @PANELS').set_index(['source','row'])
    ids=pd.MultiIndex.from_arrays([x.panel,x.row])
    z=z.loc[ids].reset_index(drop=True)
    np.testing.assert_array_equal(x.center,z.center)
    np.testing.assert_array_equal(x.chrom,z.chrom)
    out={}
    for width in [75,200,500,2000]:
        out[f'visible_{width}']=z[f'bases{width}']/(2*width+1)
    for age in ['P13','adult']:
        pc=pc_at(x,age)
        out[f'pc_{age}_c']=pc.wt.where(pc.clean.eq(True))
        out[f'pc_{age}_d']=pc.delta.where(pc.clean.eq(True))
    return pd.DataFrame(out)


def cluster(x):
    # Count all other significant RING1B gain summits in a radius, regardless of DNA support.
    w=coordinates('ring').query("direction=='gain' and clean and valid_summit")
    result={}
    for radius in [2000,10000,25000,50000]:
        n=np.empty(len(x),int)
        for c,i in x.groupby('chrom').indices.items():
            p=np.sort(w.loc[w.chrom==c,'center'])
            z=x.center.to_numpy()[i]
            n[i]=p.searchsorted(z+radius+1)-p.searchsorted(z-radius)
            n[i]-=(p.searchsorted(z+1)-p.searchsorted(z))
        result[f'gains_{radius}']=n
    return pd.DataFrame(result)


def main():
    x,v,q,g=read_set()
    frame=[x,dna_features(x,v,q,g),ring_signal(x),annotations(x),contexts(x),cluster(x)]
    for name in ['core','near','local']:frame.append(signal(x,name))
    d=pd.concat(frame,axis=1)
    assert d.columns.is_unique and all(z.index.equals(x.index) for z in frame)
    np.testing.assert_array_equal(d.cpg,d.near_nref)
    z=d.merge(read(TAB/'peak_estimates.tsv.gz')[['panel','row','total_adult','total_early']],on=['panel','row'],validate='1:1')
    np.testing.assert_allclose(z.total_adult,z.core_adult_total_all_d,atol=1e-6)
    np.testing.assert_allclose(z.total_early,z.core_P12_total_all_d,atol=1e-6)
    old=read(R/'investigations/polycomb/results/ring_site_support.tsv.gz')
    print('active summit set size',len(old),flush=True)
    f=KEEP/'properties.parquet'
    d.to_parquet(f,index=False,compression='zstd')
    write(pd.DataFrame([dict(filename=f.name,bytes=f.stat().st_size,rows=len(d),columns=len(d.columns),sha256=hash_file(f))]),
          TAB/'property_manifest.tsv')
    print('saved',d.shape,flush=True)
    s=d[d.ub_direction.eq('gain')&d.ring_direction.eq('gain')]
    cols=['core_adult_total_all_d','near_adult_ring_d','q30_near_earlier_batch_d','near_adult_ac_c','near_P12_ac_c',
          'ctrl_ac','young_ac','near_adult_ub_d','near_adult_me3_c','near_adult_me3_d','near_adult_k36me2_d']
    print(s.groupby(['panel','ac_direction'])[cols].mean().round(3).to_string())


def properties():
    m=read(TAB/'property_manifest.tsv').iloc[0]
    f=KEEP/m.filename
    assert hash_file(f)==m.sha256
    p=pd.read_parquet(f,use_threads=False)
    assert p.shape==(m.rows,m['columns'])
    return p


if __name__=='__main__':main()
