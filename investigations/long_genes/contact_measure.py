# investigations/long_genes/contact_measure.py
"""Get contact numerators and both null expectations for each gene or flank."""
from regions_long import *

KEEP=W/'retained/long_genes'
FAMILIES=['enh','gene']
SCALES=['balanced','raw']
PARTS=['observed','expected','conditional']
SCORES=[f'{s}_{k}_{g}' for s in SCALES for g in FAMILIES for k in PARTS]
EXTRA=[f'{s}_cis_{k}' for s in SCALES for k in ['near','mid','far','long']]
EXTRA.extend(f'{s}_observed_all' for s in SCALES)
NAMES=['body','up100','down100','up400','down400','up1000','down1000','first','middle','last']
PUBLIC=['d8_ctrl_m6','d8_etv1KD','d14_ctrl_NovaXP_setA','d14_etv1KD_NovaXP_setA']
CONTROL=['d8_brd4KD','d8_top1-2bKD','d14_brd4KD_NovaXP_setB']


def assignment(t):
    d=read(NUC/'long_transcripts.tsv.gz').rename(columns={'group':'panel','name':'source_name'})
    m=read(PERT/'published_transcript_mapping.tsv.gz')
    a=m[m.panel_type.eq('contact_long_gene')][['panel','source_row','tx','gid','same_symbol']]
    d=d.merge(a,on=['panel','source_row','tx'],validate='one_to_one')
    q=d.merge(t[['gid',*COLUMNS,'name','length']],on="gid",suffixes=('','_gene'),validate='many_to_one')
    assert len(q)==len(a)==604
    q['common']=np.where(q.chrom.eq(q.chrom_gene),np.maximum(0,np.minimum(q.end,q.end_gene)-np.maximum(q.start,q.start_gene)),0)
    q['fraction']=q.common/q.width
    cols=['panel','gid','name','tx','source_name','same_symbol',*COLUMNS,'chrom_gene','start_gene','end_gene','width','length','common','fraction']
    write(q[cols],TAB/'gene_identity.tsv.gz')
    print(q.groupby('panel').agg(n=('tx','size'),same=('same_symbol','sum'),complete=('fraction',lambda s:s.eq(1).sum())).to_string())
    print(q.loc[q.fraction.lt(.9),cols].to_string(index=False))
    assert q.loc[q.fraction.lt(.9),'tx'].tolist()==['ENSMUST00000193117']
    return d


def sections(t):
    # Do not shift minus-strand TSS by a base. Reverse order of genomic slices.
    a,b=t.start,t.end
    f=t.strand.eq('+')
    u=(b-a)//3
    out=[]
    for name in NAMES:
        if name=='body':i,j=a,b
        elif name=='middle':i,j=a+u,b-u
        elif name in ('first','last'):
            left=f if name=='first' else ~f
            i,j=np.where(left,a,b-u),np.where(left,a+u,b)
        else:
            left=f if name.startswith('up') else ~f
            v=int(name.removeprefix('up').removeprefix('down'))
            lo,hi={100:(0,100000),400:(100000,400000),1000:(500000,1000000)}[v]
            i,j=np.where(left,a-hi,b+lo),np.where(left,a-lo,b+hi)
        # Out-of-map bases have no support. Gene IDs remain in the table.
        out.append(t[['gid','chrom']].assign(start=i,end=j,part=name))
    return pd.concat(out,ignore_index=True)


def verify_unions(d,tag,s,bins,step,previous):
    # Independently re-sum the published transcript unions directly from bin-level data.
    result=[]
    for group in TAG:
        q=bf.merge(d.loc[d.panel.eq(group)&d.autosomal,COLUMNS],min_dist=0)
        w,width=weights(q.reset_index(drop=True),bins)
        represented=w.sum(axis=0).A1/step
        group_src=group.replace('_','_tx_')
        np.testing.assert_allclose(represented,bins[group_src])
        totals=represented@bins[SCORES].to_numpy()
        for g in FAMILIES:
            for scale in SCALES:
                rec=previous.loc[previous['sample'].eq(s)&previous.scale.eq(scale)&previous.source.eq(group_src)&
                                 previous.target.eq(g)]
                assert len(rec)==1,(group,tag,s,scale,g,len(rec))
                check=[]
                for field,col in zip(PARTS,['obs','unif_exp','cond_exp']):
                    obs=totals[SCORES.index(f'{scale}_{field}_{g}')]
                    ref=rec[col].item()
                    check.append(abs(obs-ref)/ref)
                    np.testing.assert_allclose(obs,ref,rtol=1.e-8)
                result.append(dict(sample=s,source=group,target=g,scale=scale,covered_bp=width.sum(),max_rel_err=max(check)))
    return result


def extract(tag):
    t=coords()
    d=assignment(t)
    if tag.startswith('lab'):
        names=LABS
        targets=sections(t)
    else:
        names=PUBLIC if tag=='public_unmasked' else CONTROL
        targets=t[['gid',*COLUMNS]].assign(part='body')
    if tag!='public_extended':
        previous=read(NUC/f'{tag}_enrichment.tsv.gz')
        previous=previous.loc[previous.omit.eq('none')]
    blocks=[]
    checks=[]
    for j,name in enumerate(names):
        root=NETWORK/tag
        record=json.loads((root/f'{name}.json').read_text())
        step=record['details']['bin_size']
        path=root/f'{name}.parquet'
        assert hash_file(path)==record['bins_sha'] and record['details']['sample']==name
        cols=[*COLUMNS,*SCORES,*EXTRA,*[g.replace('_','_tx_') for g in TAG]]
        bins=pd.read_parquet(path,columns=cols,use_threads=False)
        if tag!='public_extended':checks.extend(verify_unions(d,tag,name,bins,step,previous))
        if j==0 or not tag.startswith('lab'):
            base=bins[COLUMNS].copy()
            w,width=weights(targets,bins)
            w.data/=step
            frac=width/(targets.end-targets.start)
        else:assert base.equals(bins[COLUMNS])
        y=w@bins[SCORES+EXTRA].to_numpy()
        data=pd.concat([targets[['gid','part']].assign(sample=name,covered_bp=width,frac=frac),
                        pd.DataFrame(y,columns=SCORES+EXTRA)],axis=1)
        for c in [s for s in SCORES if 'observed' not in s]:assert (data.loc[data.frac.gt(0),c]>0).all()
        assert np.isfinite(y).all()
        blocks.append(data)
        print(tag,name,'n',len(data),'body fraction >=.5',np.sum((frac>=.5)&targets.part.eq('body')),flush=True)
    q=pd.concat(blocks,ignore_index=True)
    assert not q.duplicated(['gid','sample','part']).any()
    if tag.startswith('lab'):
        assert q.groupby(['gid','part']).frac.nunique().max()==1
    zero=q[q.part.eq('body')&q.frac.ge(.5)][SCORES].eq(0).sum()
    print('minimum support zero counts',dict(zero[zero>0]))
    out=KEEP/f'{tag}.parquet'
    q.to_parquet(out,index=False,compression='zstd')
    write(q.loc[q.part.eq('body')],TAB/f'{tag}_counts.tsv.gz',float_format='%.10g')
    if checks:write(pd.DataFrame(checks),TAB/f'{tag}_verified.tsv')
    print(out,q.shape,hash_file(out),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['lab100','lab25','public_unmasked','public_extended'])
    extract(p.parse_args().tag)
