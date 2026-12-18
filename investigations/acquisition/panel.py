# investigations/acquisition/panel.py
"""Supply one row per 500 bp window in either developmental tail under at least one split."""
from reach import *
from summits import cre_table,nearest_cre

CONTEXT=['chrom','start','end','center','n','nref','n5','visible','gc','masked_cg','any_tss','transcript_start',
         'coding_start','refseq_start','cage','cage_cerebellum','island','island_unmasked','coding_body',
         'all_body','exon','repeats','repeats_bp','distal','ring_gain','ring_tested','ub_gain','ub_tested',
         'atac_gain','atac_loss','ac_gain','ac_loss','me3_gain']
SELECTION=['k4','ring','both','k4_alone','ring_alone','neither','atac','all_three','ac','ac_loss','k27']
SCORES=['screen','total_adult','total_P12','total_normal','total_interaction','mc_adult','hmc_adult']


def check(y,selected):
    compare=[]
    ref=read(TAB/'reach_splits.tsv.gz')
    for e,a in FOLDS:
        code=str(e)+str(a)
        for group,sel in [('gain20',y['gain'+code]),('loss20',y['loss'+code])]:
            stats=ref.query("early==@e and late==@a and model=='main' and group==@group").set_index('signal')
            for label in SELECTION+['all']:
                members=sel & (y['flag_'+label] if label!='all' else True)
                assert members.sum()==stats.loc[label,'n']
                for field in SCORES:
                    obs=y.loc[members,field+code].mean()
                    np.testing.assert_allclose(obs,stats.loc[label,field],atol=1.e-5)
                compare.append(dict(group=group,early=e,late=a,signal=label,n=int(members.sum()),
                      coordinates=y.loc[members,['chrom','center']].drop_duplicates().shape[0],
                      distal=int(y.loc[members,'distal'].sum()),
                      independent_elements=y.loc[members&y.cre_distance.le(500),'cre_order'].nunique(),
                      median=float(y.loc[members,'total_adult'+code].median()),
                      median_interaction=float(y.loc[members,'total_interaction'+code].median())))
    write(pd.DataFrame(compare),TAB/'panel_check.tsv')


def main():
    frames=[]
    for c in AUTO:
        z=locations(c,include_cov=True)
        votes={}
        for e,a in FOLDS:
            code=str(e)+str(a)
            design,_=age_indices(e,a)
            y=z[[f'total{j}' for j in design]].to_numpy(float)
            delta=y[:,2:].mean(1)-y[:,:2].mean(1)
            votes['gain'+code]=delta>=20
            votes['loss'+code]=delta<=-20
        ok=np.any(np.stack(list(votes.values())),axis=0)
        k=z[ok].reset_index(drop=True)
        v=pd.DataFrame(votes).loc[ok].reset_index(drop=True)
        for p in ['gain','loss']:v[p+'_votes']=v[[p+str(e)+str(a) for e,a in FOLDS]].sum(axis=1).astype('i1')
        scores=[]
        for e,a in FOLDS:
            o=values(k,e,a)
            scores.append(o[SCORES].add_suffix(str(e)+str(a)))
        main=dict(contrast_sets(k))['main']
        flags=pd.DataFrame({'flag_'+name:main[name] for name in SELECTION})
        frame=pd.concat([k,v,*scores,flags],axis=1)
        assert frame.columns.is_unique and np.array_equal(frame.center,frame.start+250)
        frames.append(frame)
        print(c,len(frame),flush=True)
    x=pd.concat(frames,ignore_index=True)
    assert not x.duplicated(['chrom','start']).any()
    out=KEEP/'panel.parquet'
    x.to_parquet(out,compression='zstd',index=False)
    cre=nearest_cre(x,cre_table())
    print('panel',x.shape,hash_file(out),flush=True)
    cre.to_parquet(KEEP/'panel_cre.parquet',compression='zstd',index=False)
    keep=CONTEXT+['gain_votes','loss_votes',*[p+str(e)+str(a) for e,a in FOLDS for p in ['gain','loss',*SCORES]],
          *['flag_'+k for k in SELECTION],*[k+'_'+t for k in EXPOSURES for t in ['c','d','pool','strict','df']]]
    compact=pd.concat([x[keep],cre[['cre_peak','cre_order','cre_distance','cre_ref_type','cre_gc_trajectory']]],axis=1)
    check(compact,SELECTION)
    f=TAB/'windows.parquet'
    compact.to_parquet(f,compression='zstd',index=False)
    p=pd.read_parquet(f,use_threads=False)
    assert p.equals(compact)
    print('download',compact.shape,hash_file(f),flush=True)
    print(pd.crosstab(compact.gain_votes,compact.loss_votes),flush=True)
    rows=[]
    for file in [out,KEEP/'panel_cre.parquet',f]:
        rows.append(dict(file=file.name,bytes=file.stat().st_size,sha256=hash_file(file)))
    write(pd.DataFrame(rows),TAB/'panel_files.tsv')


if __name__=='__main__':main()
