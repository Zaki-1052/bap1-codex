# investigations/contacts/code/verify.py
"""Check deliverable consistency and inventory retained inputs without touching lab files."""
from common import *
import gzip,re,subprocess,shlex,ast
from PIL import Image
import pyarrow as pa
from scipy.stats import spearmanr
pa.set_cpu_count(1);pa.set_io_thread_count(1)

def read(name):
    return pd.read_csv(OUT/name,sep='\t')

def inventories():
    tables=[]
    for p in sorted([*OUT.glob('*_files.tsv'),OUT/'rna_bin_sources.tsv']):
        z=read(p.name)
        if not {'path','bytes','sha256'}<=set(z.columns): raise ValueError(p)
        tables.append(z.assign(manifest=p.name))
    known=pd.concat(tables,ignore_index=True)
    assert known.groupby('path').sha256.nunique().max()==1
    known=known.groupby('path',as_index=False).agg(bytes=('bytes','first'),sha256=('sha256','first'),
                       manifest=('manifest',lambda x:','.join(x)))
    n=0
    for f in known.itertuples():
        p=Path(f.path)
        assert p.is_file() and p.stat().st_size==f.bytes,(p,f.bytes)
        if f.bytes<10_000_000:
            with p.open('rb') as src: assert hashlib.file_digest(src,'sha256').hexdigest()==f.sha256,p
            n+=1
    tsv(known,'input_index.tsv')
    print(len(known),'distinct inputs checked for existence and length;',n,'under 10 MB rehashed')
    products=[]
    for p in sorted(CACHE.rglob('*')):
        if not p.is_file(): continue
        size=p.stat().st_size
        assert size>0
        rel=p.relative_to(CACHE)
        name=rel.name
        branch=rel.parts[0]
        if branch=='maps': stage='ice' if name.endswith('_ice.npy') else 'raw_maps'
        elif branch=='promoter_contacts': stage='features' if name.startswith('features_') else 'contact_data'
        elif branch=='trans': stage='trans_early' if name.startswith(('early','pure')) else 'trans_contacts'
        elif branch=='deep': stage='deep_em'
        elif branch=='tree': stage='tree_cv'
        elif branch=='band25': stage='band25'
        elif name.startswith('loops_'): stage='loops.R'
        elif name.startswith('mirror_'): stage='mirror'
        elif name.startswith('peaks_'): stage='annotations'
        elif name.startswith('rna_bins.'): stage='count_rna'
        else:
            stage={'annotated_genes':'annotations','atac_mask':'atac_mask','axis25':'axis_table','bins':'annotations',
                   'context25':'k36_context','elements':'prepare','genes':'prepare','k36_balance':'k36_balance',
                   'multi25':'multi25','multi25_effects':'multi25','pc1_bins':'development','pc_predictors':'pc_predict',
                   'pilot25':'orthogonal','pilot_tests':'pilot_tests','rna25':'rna_map','rna_adult':'prepare',
                   'rna_P13':'prepare','rna_weights':'balance_rna','transcript_windows':'prepare','weights':'balance'}[p.stem]
        products.append([rel.as_posix(),size,stage])
    q=pd.DataFrame(products,columns=['relative_path','bytes','regenerate_with'])
    print('retained',len(q),'files',int(q.bytes.sum()),'bytes')
    tsv(q,'retained.tsv')

def genome():
    b=pd.read_csv(OUT/'axis25_exact.tsv.gz',sep='\t',float_precision='round_trip')
    assert len(b)==87797 and b.ncg.sum()==17587064 and b.ncg.min()>=10
    assert not b.duplicated(['chrom','start']).any()
    assert b.start.mod(25000).eq(0).all() and b.end.sub(b.start).eq(25000).all()
    np.testing.assert_allclose(b.mc+b.hmc,b.total,atol=2.e-8)
    for lab,source,key in [('total','U',.419778),('fraction','PC',.436561)]:
        np.testing.assert_allclose(spearmanr(b[lab],b[source]).statistic,key,atol=2.e-6)
    d=read('axis25_grid.tsv')
    z=b.groupby(['uq','pq'])[['total','mc','hmc','fraction']].mean().reset_index()
    np.testing.assert_allclose(d[['total','mc','hmc','fraction']],z[['total','mc','hmc','fraction']],atol=1.e-8)
    g=read('axis_grid_models.tsv')
    for f in ['total','mc','hmc','fraction']:
        sub=g[g.measurement==f].sort_values(['U','P'])
        np.testing.assert_allclose(sub.mean_shift,d[f],atol=1.e-8)
    e=read('rna_adjust_gains.tsv')
    select=e[(e.cohort=='all')&(e.model1=='base_RNA')&(e.outcome=='fraction')].iloc[0]
    assert select.chrom_better==19 and abs(select.delta_q2-.00893768)<1.e-7
    q=read('atac_mask_summary.tsv')
    assert q[q['mask'].eq('full')].sites.eq(14059220).all()
    print('CpG grid, component sums, all library means, rank correlations, RNA and ATAC tests passed')
    # Compare all 25 crossed groups with the independent companion implementation.
    p=ROOT.parent/'composition/results/lab_check.tsv'
    if p.is_file():
        ref=pd.read_csv(p,sep='\t').set_index('panel')
        ids=[f'U{u}_P{v}' for u,v in zip(d.U_quintile,d.PC_quintile,strict=True)]
        if set(ids)<=set(ref.index):
            np.testing.assert_allclose(ref.loc[ids,'independent_pp'],d.total,atol=1.e-6)
            print('Matched parental independent classification sum for every group')
    k=read('k36_grid.tsv')
    s=read('k36_grid_models.tsv')
    for idx,row in s.query('spec=="pooled" and stage=="adult"').iterrows():
        field='adult_'+row.mark+'_response'
        a=k[k.outcome.eq(field)&k.spec.eq('pooled')].pivot(index='k',columns='u',values='mean')
        np.testing.assert_allclose(row.difference,a.loc[5,5]-a.loc[5,1]-a.loc[1,5]+a.loc[1,1],atol=1.e-6)
    a=read('k36_three.tsv')
    assert len(a)==125 and a.bins.sum()==len(b)
    w=read('k36_balance_checks.tsv.gz')
    assert w.range_after.abs().max()<1.e-5
    h=read('gene_context_samples.tsv')
    h=h.query('cohort=="long" and grouping=="k36me2_level" and n_quantiles==5 and outcome=="deep_CA"')
    assert len(h)==8 and h[h.group.eq('mut')].interaction.min()>h[h.group.eq('ctrl')].interaction.max()
    print('H3K36me2, 3-way context, balance, GST and per-library CA checks passed')

def developmental():
    h=read('held_folds.tsv')
    for k in ['all','higher','rest']:
        q=h.loc[h.subset.eq(k)]
        assert len(q)==81
        a=q.held_adult_mut-q.held_adult_ctrl-q.held_young_mut+q.held_young_ctrl
        np.testing.assert_allclose(a,q.interaction,atol=1.e-8)
        if k!='all': assert (a>0).all() if k=='higher' else (a<0).all()
    d=read('switch_atlas.tsv')
    assert len(d)==164 and d.gene.is_unique
    m=d.control_age.lt(0)&d.control_age_padj.lt(.05)
    a=m&d.in_A
    assert m.sum()==93 and a.sum()==26 and (a&d.RNA_reversal).sum()==7
    dif=read('direction_coordinate_sensitivity.tsv')
    for group,x in dif.groupby(['age','direction']):
        assert len(x)==2 and x.bins.nunique()==1 and x.n_positive.nunique()==1
    assert read('loop_reproduction_source.tsv').diff_calls.eq(0).all()
    print('Contrasts recomputed in all held-out splits, gene assignments, PC1 labels and loop reconstruction passed')

def partners():
    g=read('predictions_main_full_ridge.tsv.gz')
    summary=read('model_main_full_ridge.tsv')
    for row in summary.itertuples():
        y=g.y.to_numpy()
        err=g[row.model].to_numpy()-y
        np.testing.assert_allclose(row.q2,1-err.dot(err)/((y-y.mean())**2).sum(),atol=1.e-8)
    m=read('choice_P13_ice_ctrl.tsv').query('subset=="twofold" and outcome=="fraction"').iloc[0]
    raw=read('choice_chrom_P13_ice_ctrl.tsv.gz').query('subset=="twofold" and outcome=="fraction"')
    assert raw.triples.sum()==m.triples==2601998 and raw.anchors.sum()==m.anchors==84721
    np.testing.assert_allclose(m.win_fraction,raw.weighted_wins.sum()/raw.anchors.sum(),atol=1.e-8)
    x=read('partner_covariance.tsv')
    np.testing.assert_allclose(x.query('subset=="twofold" and outcome=="fraction" and adjustment=="unadjusted"').win.item(),
                               m.win_fraction,atol=1.e-8)
    assert len(read('abc_restored_pairs.tsv.gz'))==14457
    print('Recomputed promoter Q2, equidistant pair proportions, second implementation and ABC restoration passed')

def project():
    for p in (ROOT/'code').glob('*.py'): ast.parse(p.read_text())
    for name in ['run.sh','reproduce.sh']:subprocess.run(['bash','-n',str(ROOT/name)],check=True)
    cmd=subprocess.check_output(['bash',str(ROOT/'reproduce.sh'),'preview'],env={**os.environ,'SHOW_ONLY':'1'},text=True)
    tags=[]
    for line in cmd.splitlines():
        args=shlex.split(line.replace('USE_DIFFHIC=1 ',''))
        assert args[:2]==['bash','run.sh']
        stage=args[2]
        assert (ROOT/'code'/(stage if stage.endswith('.R') else stage+'.py')).is_file()
        tags.append((stage,args[3]))
    assert len(tags)==len(set(tags))
    print('Replay',len(tags),'unique stage tags. Both shell scripts and Python sources parse')
    for image in FIG.glob('*.png'):
        with Image.open(image) as im:
            assert min(im.size)>500
            im.verify()
        assert image.with_suffix('.svg').is_file() and image.with_suffix('.pdf').is_file()
    for p in OUT.glob('*.tsv*'):
        if p.suffix not in ['.tsv','.gz']: continue
        with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open('rt')) as f:
            assert f.readline() and f.readline(),p
    print('Read image files and headers of all results')
    links=[]
    for p in ROOT.glob('*.md'):
        for rel in re.findall(r'\]\(([^)]+)\)',p.read_text()):
            if '://' in rel or rel.startswith('#'): continue
            rel=rel.split('#')[0]
            if rel in ['logs/verify-delivery.log','SHA256SUMS']:continue
            target=p.parent/rel
            if not target.exists(): links.append((p.name,rel))
    assert not links,links
    print('All local Markdown links checked except current log and final checksum file')
if __name__=='__main__':
    info()
    inventories();genome();developmental();partners();project()
    print('All checks complete.')
