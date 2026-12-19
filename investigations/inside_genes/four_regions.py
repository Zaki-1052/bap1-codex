# investigations/inside_genes/four_regions.py
"""Evaluate both marks in the same Bap1 DNA libraries at active H2AK119ub gains.

Use the original four sets of weights. Rejoin to the primary protein-coding
annotation, public RNA samples and original summit file. Record every
coverage restriction explicitly. All coordinates are BED except "center",
a point at the named zero-based base.
"""
from blocks import *
from scipy.stats import t as student
import statsmodels.api as sm
import bioframe

RNA=R/'investigations/rna/tables'
ARMS=['lowM_lowK','lowM_highK','highM_lowK','highM_highK']
FOCAL='lowM_highK_minus_highM_lowK'
TESTS={**dict(zip(ARMS,np.eye(4))),
    FOCAL:[0,1,-1,0],'K_average':[-.5,.5,-.5,.5],'M_average':[-.5,-.5,.5,.5],
    'high_both_minus_low_both':[-1,0,0,1],'difference_of_differences':[1,-1,-1,1],
    'K_at_highM':[0,0,-1,1],'K_at_lowM':[-1,1,0,0],'M_at_highK':[0,-1,0,1],'M_at_lowK':[-1,0,1,0]}
PRIMARY=['window','core','shoulder','flank','gene','distant_body','promoter']
AUX=['depth5','reads','visible']
COORDS=['landmark','chrom','start','end','center','ensembl','gene']


def inputs():
    inventory=read(POLY/'methyl_keys_sources.tsv')
    for t in inventory.itertuples():
        assert hash_file(POLY/t.file)==t.sha256
    whole=read(POLY/'methyl_keys_main.tsv')
    genes=read(POLY/'methyl_keys_genes.tsv')
    assert len(whole)==4752 and len(genes)==760 and genes.ensembl.is_unique
    assert whole.landmark.is_unique and whole.in_760.sum()==len(genes)
    np.testing.assert_array_equal(whole.set_index('landmark').loc[genes.landmark,'gene'],genes.gene)
    for label,group in [('main',whole),('genes',genes)]:
        assert set(group.chrom)==set(AUTO) and group.assignments.eq(288).all()
        np.testing.assert_allclose(group[ARMS].sum(),1.,atol=1.e-10)
        assert group[ARMS].values.min()>=0
        assert (group.center-group.start).eq(2000).all() and (group.end-group.center).eq(2001).all()
        w=read(POLY/f'methyl_disjoint_{label}_weights.tsv.gz')
        assert sorted(w.split.unique())==list(range(-1,8))
        repeated=w.loc[w.split>=0].groupby('landmark')[ARMS].mean().loc[group.landmark]
        np.testing.assert_allclose(group[ARMS],repeated,atol=1e-14)
    ub=read(OUT/'ub.tsv.gz')
    idx=whole.landmark.str.removeprefix('ub_').astype(int)
    site=ub.iloc[idx].reset_index(drop=True)
    assert site.clean.all() and site.direction.eq('gain').all()
    np.testing.assert_array_equal(whole.center,site.center)
    np.testing.assert_array_equal(whole.chrom,site.chrom)
    pieces=read(POLY/'coding_segments.tsv.gz').rename(columns={'id':'ensembl'})
    pieces=pieces[pieces.ensembl.isin(genes.ensembl)].copy()
    assert pieces.scope.eq('coding').all()
    dna=read(OUT/'genes.tsv.gz').set_index('ensembl').loc[genes.ensembl].reset_index()
    obs=read(POLY/'timing_genes.tsv.gz').set_index('landmark').loc[genes.landmark].reset_index()
    for a,b in [(dna.gene_id,obs.id25),(dna.name,genes.gene),(genes.chrom,dna.chrom),
                (dna.ensembl,obs.ensembl),(dna.strand,obs.strand)]:
        np.testing.assert_array_equal(a,b)
    assert (genes.start>=dna.start).all() and (genes.end<=dna.end).all()
    assert (dna.end-dna.start).eq(obs.length).all()
    aux=read(POLY/'methyl_disjoint_genes.tsv').set_index('landmark').loc[genes.landmark]
    np.testing.assert_array_equal(aux.id10,genes.id10)
    assert np.max(abs(aux.log2_adult_genotype.to_numpy()-obs.log2_adult_genotype.to_numpy()))<1.e-8
    dna['landmark']=genes.landmark
    segments=pieces.merge(dna[['ensembl','landmark']],on='ensembl',validate='m:1')
    print('fixed gene units',len(genes),'selected disjoint pieces',len(segments),flush=True)
    print('lab peak overlap with ac',site.peak_ctrl_ac.value_counts().to_dict(),flush=True)
    return whole,genes,dna,segments,obs


def independent_gene_check(genes,obs):
    # Fit the age-specific regressions using explicit nuisance indicators and
    # the log-count contrast per library, independent of gene-level fits.
    samples=read(RNA/'public_rnaseq_biology.tsv')
    total=read(RNA/'salmon_joint_unadjusted_normalized_counts.tsv').set_index('gene_id')
    assert set(samples.accession)==set(total.columns) and samples.public_name.is_unique
    sample=[f'RNAseqLate{g}{k}' for g in ['Ctrl','Mut'] for k in [3,5,6,7]]
    separate=samples.public_name.isin(sample)
    assert separate.sum()==8 and samples.stage[separate].eq('adult').all()
    scores=np.log2(total.loc[genes.id10,samples.accession].values+.5)
    assert np.isfinite(scores).all() and scores.shape==(760,24)
    report=read(POLY/'methyl_gene_age.tsv').set_index(['subset','contrast','age'])
    p=genes[ARMS].to_numpy()
    direct=obs[['log2_early_genotype','log2_adult_genotype']].to_numpy()
    result=[]
    for choice in ['held_adult','all']:
        for arm,contrast in TESTS.items():
            weights=p@contrast
            response=weights@scores
            fits=[]
            for time,stage in enumerate(['p12','adult']):
                flag=samples.stage.eq(stage)
                if stage=='adult' and choice=='held_adult':flag&=separate
                z=samples.loc[flag]
                keys=pd.MultiIndex.from_frame(z[['age_days','sex','birth_date','collection_date']])
                v=pd.get_dummies(pd.factorize(keys)[0],dtype=float).to_numpy()
                x=np.column_stack([v,z.condition.eq('mut').to_numpy(float)])
                assert np.linalg.matrix_rank(x)==x.shape[1]
                reg=sm.OLS(response[flag],x).fit()
                fits.append((reg.params[-1],reg.bse[-1]**2,reg.df_resid,weights@direct[:,time]))
            a,b=fits
            var=a[1]+b[1]
            fits.append((b[0]-a[0],var,var**2/(a[1]**2/a[2]+b[1]**2/b[2]),b[3]-a[3]))
            for age,(b,v,df,f) in zip(['P11_P12','adult','adult_minus_early'],fits):
                score=report.loc[choice,arm,age]
                half=student.ppf(.975,df)*np.sqrt(v)
                np.testing.assert_allclose([b,b-half,b+half,df,f],
                    score[['estimate','individual_low','individual_high','individual_df','full_adjusted']].to_numpy(float),
                    atol=1e-7)
                result.append(dict(contrast=arm,roster=choice,age=age,value=b,lo=b-half,hi=b+half,df=df,joint=f))
    x=pd.DataFrame(result)
    write(x,TAB/'four_rna_check.tsv')
    print('Reconstructed all supplied RNA comparisons from normalized counts',
          x[x.contrast==FOCAL].round(5).to_string(index=False),flush=True)


def windows(g,ref,parts):
    def side(a,b):
        return g[['landmark','chrom']].assign(start=g.center+a,end=g.center+b)
    def both(b):
        return pd.concat([side(-b[1],-b[0]),side(b[0]+1,b[1]+1)],ignore_index=True)
    q=g[['landmark',*COLUMNS]]
    body=ref[['landmark',*COLUMNS]]
    tss=ref[['landmark','chrom']].assign(start=ref.tss-1000,end=ref.tss+1001)
    # Remove +-10 kb around *every* primary summit to isolate the response
    # far away inside the annotated, disjoint body.
    other=bioframe.subtract(parts[['landmark',*COLUMNS]],side(-10000,10001)[COLUMNS])
    assert set(other.landmark)<=set(ref.landmark)
    assert not overlap_mask(other,side(-10000,10001)).any()
    arms={'window':q,'core':side(-200,201),'shoulder':both([200,2000]),
          'flank':both([2000,10000]),'gene':body,'distant_body':other,'promoter':tss}
    assert list(arms)==PRIMARY
    checks=blacklists()|{'gap':bed(tiles.GAP)}
    for tag,d in arms.items():
        assert d.start.ge(0).all() and d.end.le(d.chrom.map(LENGTHS)).all() and (d.end>d.start).all()
        d=d.copy()
        for k,b in checks.items():d[k]=overlap_mask(d,b)
        d['bp']=d.end-d.start
        d['part']=tag
        yield d


def integrate(t,pos,ref,y,n,mode,chrom):
    loc=t[['landmark','chrom','start','end']].copy()
    if mode=='visible':
        f=W/'retained/masking'/f'{chrom}.npy'
        assert hash_file(f)==read(tiles.MASK/'sequence.tsv').set_index('chrom').loc[chrom,'packed']
        mask=np.unpackbits(np.load(f),count=LENGTHS[chrom])
        selected=(mask[pos]&mask[pos+1]).astype(bool)
    elif mode=='depth5':selected=n.min(1)>=5
    else:selected=np.ones(len(pos),bool)
    p=pos[selected]
    cuts=p.searchsorted(loc[['start','end']].to_numpy())
    refcuts=ref.searchsorted(loc[['start','end']].to_numpy())
    assert np.all(cuts[:,1]>=cuts[:,0])
    # An interval may overlap another queried summit. Each location is
    # evaluated in its own right and clustered by chromosome in uncertainty.
    local=pd.Index(pd.unique(loc.landmark),name='landmark')
    codes=local.get_indexer(loc.landmark)
    dx=cuts[:,1]-cuts[:,0]
    gr=np.repeat(codes,dx)
    ix=np.repeat(cuts[:,0]-np.r_[0,np.cumsum(dx)[:-1]],dx)+np.arange(dx.sum())
    h=np.flatnonzero(selected)[ix]
    r=y[h][:,:,[2,0,1]].astype(float)
    d=n[h].astype(float)
    den=ag(gr,d,len(local))
    count=np.bincount(gr,minlength=len(local))
    ref_n=np.bincount(codes,weights=refcuts[:,1]-refcuts[:,0],minlength=len(local))
    assert (count<=ref_n).all()
    if mode=='reads':
        scale=den
    else:
        r/=d[:,:,None]
        scale=np.broadcast_to(count[:,None],den.shape)
    numerator=ag(gr,r.reshape(len(gr),48),len(local)).reshape(-1,16,3)
    means=np.divide(100*numerator,scale[:,:,None],out=np.full_like(numerator,np.nan),where=scale[:,:,None]>0)
    assert (np.isfinite(means).all(axis=(1,2))==(count>0)).all()
    if len(local):
        # Verify both a high-CpG unit and the first unit with a direct scan.
        for j in np.unique([0,count.argmax()]):
            wanted=np.zeros(len(pos),bool)
            for u,v in loc.loc[loc.landmark==local[j],['start','end']].to_numpy():
                wanted|=(pos>=u)&(pos<v)
            wanted&=selected
            assert wanted.sum()==count[j]
            if count[j]:
                vals=y[wanted][:,:,[2,0,1]]
                q=n[wanted][:,:,None]
                expected=100*(vals.sum(0)/q.sum(0) if mode=='reads' else (vals/q).mean(0))
                np.testing.assert_allclose(means[j],expected,atol=1e-9)
    frame=pd.DataFrame(means.reshape(-1,48),columns=LAB_FIELDS,index=local)
    frame['n']=count
    frame['nref']=ref_n.astype(int)
    frame['coverage_mean']=den.mean(1)
    info=t.groupby('landmark').agg(bp=('bp','sum'),cre=('cre','max'),artifact=('artifact','max'),gap=('gap','max'))
    frame=frame.join(info,validate='1:1')
    return frame.reset_index().assign(chrom=chrom,scope=mode)


def main():
    whole,gene,annotation,parts,obs=inputs()
    independent_gene_check(gene,obs)
    selected=pd.concat(list(windows(whole,annotation,parts)),ignore_index=True)
    selected=selected.sort_values(['chrom','start','end'])
    write(selected,TAB/'four_coordinates.tsv.gz')
    all_frames=[]
    for c in AUTO:
        t=monotonic()
        ref,pos,y,n=tiles.raw(c)
        subset=selected[selected.chrom==c]
        for label,d in subset.groupby('part'):
            if d.empty:continue
            all_frames.append(integrate(d,pos,ref,y,n,label,c))
            if label=='window':
                for mode in AUX:all_frames.append(integrate(d,pos,ref,y,n,mode,c))
        print(c,len(all_frames),round(monotonic()-t,2),flush=True)
    x=pd.concat(all_frames,ignore_index=True)
    assert not x.duplicated(['scope','landmark']).any()
    a,b,d=[x[x.scope==k].set_index('landmark').loc[whole.landmark] for k in ['window','core','shoulder']]
    assert (a.n==b.n+d.n).all() and (a.nref==b.nref+d.nref).all()
    def sums(f):
        return np.nan_to_num(f[LAB_FIELDS].to_numpy()*f.n.to_numpy()[:,None],nan=0.)
    np.testing.assert_allclose(sums(a),sums(b)+sums(d),atol=1.e-7)
    assert not (a.cre|a.artifact|a.gap).any()
    path=TAB/'four_dna.parquet'
    x.to_parquet(path,compression='zstd',index=False)
    assert x.equals(pd.read_parquet(path,use_threads=False))
    print('DNA',hash_file(path))
    print(x.groupby('scope').agg(landmarks=('landmark','size'),observations=('n','sum'),minimum=('n','min'),
           zero=('n',lambda v:v.eq(0).sum()),artifact=('artifact','sum'),gap=('gap','sum'),cre=('cre','sum')).to_string())
    sources=[POLY/'methyl_keys_sources.tsv',POLY/'coding_segments.tsv.gz',POLY/'methyl_gene_age.tsv',
             OUT/'genes.tsv.gz',OUT/'ub.tsv.gz',RNA/'salmon_joint_unadjusted_normalized_counts.tsv',
             RNA/'public_rnaseq_biology.tsv',tiles.TAB/'tiles.tsv',path,TAB/'four_coordinates.tsv.gz']
    write(pd.DataFrame([dict(file=f.relative_to(R),sha256=hash_file(f)) for f in sources]),TAB/'four_sources.tsv')


if __name__=='__main__':main()
