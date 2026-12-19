# investigations/state_mixture/code/verify.py
"""Cross-check source hashes, central estimates, release artifacts and generating stages."""
import re
import gzip
from common import *
import pyarrow.parquet as pq
from effects import stat


def verify_inputs():
    source = readtab(OUT/'inputs.tsv')
    for row in source.itertuples():
        path = relocated(row.source) if Path(row.source).is_absolute() else R/row.source
        assert path.stat().st_size==row.bytes and sha(path)==row.sha256, path
    assert len(source)==41
    print('Verified all',len(source),'source identities.')
    reference = W/'reference_data/mm10_full/mm10.fa'
    old = readtab(MASKS/'reference_checks.tsv')
    assert reference.is_file() and reference.with_suffix('.fa.fai').is_file()
    assert sha(reference) in old.sha256.to_list()
    print('Confirmed full reference FASTA against upstream digest.',flush=True)


def verify_contrasts():
    x = positions()
    raw = bulk_counts()
    assert np.array_equal(raw,bulk_counts('end_short')+bulk_counts('end_long'))
    assert (bulk_counts('end_dup')>=raw).all()
    tab = readtab(OUT/'endpoint_recount.tsv')
    assert np.array_equal(tab.library,NAMES) and np.array_equal(tab['counts'],raw.sum(0))
    assert (tab.identical==258052).all() and tab.identical.sum()==3096624
    assert (x.clear&x.away).sum()==50091 and x.clear.sum()==129861
    assert readtab(OUT/'states.tsv').n.sum()==28579
    print('Verified 3,096,624 bulk endpoint counts against independent recount and length sums.')
    p = parquet(OUT/'panels.parquet')
    main = p[p['mode'].eq('main')&p.split.eq('11')].set_index('name').ordered_ids.to_dict()
    assert len(np.intersect1d(main['R_gain'],main['L_both']))==0
    assert len(np.intersect1d(main['R_gain'],main['G_both']))==28
    for arm in ['F','M']:
        rows=p[p['mode'].eq('main')&p.arm.eq(arm)&p.kind.isin(['specific','bright','pair','similar'])]
        assert len(rows)==58 and (rows.number==500).all()
        ids=np.unique(np.concatenate(rows.ordered_ids.to_list()))
        assert (x.nearest_target.to_numpy()[ids]>5000).all()
        print('Distant marker selection',arm,'distinct rows',len(ids))
    for a,b,delta in [('G_both','G_neither',.3903),('L_acloss','L_rest',-.4650),
                      ('R_gain','R_below',.7864),('L_both','G_acloss',.7318)]:
        y=np.log2(raw[main[a]].mean(0)/raw[main[b]].mean(0))
        fit=stat(y)
        assert fit['permutations']==2
        np.testing.assert_allclose(fit['effect'],delta,atol=.00006)
        print(a,b,'n',len(main[a]),len(main[b]),'log2',fit['effect'],'interval',fit['lo'],fit['hi'])
    summary=readtab(OUT/'opposite_reference.tsv')
    profiles=readtab(OUT/'opposite_profiles.tsv.gz')
    for z in summary.itertuples():
        ref=profiles[(profiles['mode']==z.mode)&(profiles.split==z.split)&(profiles.distal==z.distal)&
                     (profiles.disjoint==z.disjoint)&(profiles.ref==z.ref)&profiles.state.isin(EARLIER)]
        assert len(ref)==8 and ref.positive_totals.all()
        agree=int(((ref.a_vs_adult<1.)&(ref.b_vs_adult>1.)).sum())
        assert agree==z.n_earlier_opposed
        if not z.disjoint:assert agree==8
    print('Reconstructed direction counts for all',len(summary),'variants.')
    ctrl=readtab(OUT/'recovery_calibrated.tsv')
    assert ((ctrl.a_vs_adult<1)&(ctrl.b_vs_adult>1))[ctrl.donor.ne(GC)].all()
    print('All calibrated variants checked.')
    for key in ['targets','ages','opposite']:
        path=F/(key+'.pdf')
        assert path.read_bytes().startswith(b'%PDF-') and path.stat().st_size>20000
        assert (F/(key+'.png')).stat().st_size>60000
    ages=readtab(OUT/'figure_age_libraries.tsv').query("group=='P04P07diff'")
    for train,g in ages.groupby('train'):
        assert g['sample'].to_list()==NAMES
        v=g.ratio.to_numpy(float)
        assert v[BULK].min()>v[~BULK].max()
        np.testing.assert_allclose(v[BULK].mean()-v[~BULK].mean(),.149,atol=.0001)
    print('Figures present and both differentiating-age directions checked.')


def verify_models():
    primary=readtab(OUT/'paired_primary.tsv')
    checks=readtab(OUT/'proof_checks.tsv')
    assert len(primary)==len(checks)==168 and checks.minimum.notna().sum()==107
    assert checks.minimum.dropna().min()>1.e-9
    cuts=primary.query("rule=='simultaneous' and origin=='free' and scope=='all'")
    assert len(cuts)==4 and not cuts.compatible_outer.any() and cuts.extra_lo.min()>.05
    print('All primary direct-ratio certificates present and consistent.')
    series=[]
    for arm in ['F','M','both']:
        for part in ['main','sensitivity']:
            k=f'{part}_{arm}.tsv.gz'
            bounds=readtab(OUT/('prediction_pairs_'+k))
            tol=.004 if part=='main' else .012
            assert np.max(bounds.attained_min-bounds.pred_min)<tol+2.e-6
            assert np.max(bounds.pred_max-bounds.attained_max)<tol+2.e-6
            assert (bounds.attained_min<=bounds.attained_max+1.e-6).all()
            series.append(len(bounds))
    print('Verified all',sum(series),'paired prediction limits against saved attainable values.')
    c=readtab(OUT/'ratio_calibration_counts.tsv')
    assert c[c.condition=='actual'].free_reject.eq(2).all()
    assert c[c.condition!='actual'].free_reject.eq(0).all()
    z=readtab(OUT/'projection.tsv').query("mode=='main' and assay=='end' and scale=='anchor' and group=='whole'")
    orig=z[z.basis=='states'].iloc[0]
    np.testing.assert_allclose([orig.control_fraction,orig.fraction],[.78319663,.08928553],atol=1.e-7)
    assert orig.leave_library_residual_min>0
    print('Projection and control checks complete.')


def inventory():
    # All large retained matrices use the original public peak order or a documented subset.
    groups = {'fine.i4':('fine.R','Pseudotime quartile totals by library and reference peak'),
              'cell_profiles.f8':('cell_profiles.R','Equal and matched per-cell ATAC profiles'),
              'diff_indptr.i4':('anchor_matrix.R','Sparse column pointers for differentiating cells'),
              'diff_row.i4':('anchor_matrix.R','Zero-based sparse row indices for distant peaks'),
              'diff_values.u1':('anchor_matrix.R','Original capped insertion counts for nonzeros')}
    retained=[]
    for name,(source,description) in groups.items():
        path=K/name
        retained.append(dict(path=str(path),role=description,regenerate='code/'+source,
                             bytes=path.stat().st_size,sha256=sha(path)))
    write(pd.DataFrame(retained),'retained.tsv')
    stagefiles={}
    scriptlogs={}
    for log in sorted((HERE/'logs').glob('*.log'),key=lambda f:f.stat().st_mtime_ns):
        lines=log.read_text().splitlines()
        if not lines or not lines[-1].startswith('exit 0 at '):continue
        if 'stage script(s) current at launch' not in lines:continue
        cmd=lines[lines.index('stage script(s) current at launch')+1].strip()
        script=re.search(r'code/([A-Za-z_]+\.(py|R))',cmd).group(1)
        code=HERE/'code'/script
        logrow=next(s for s in lines if s.endswith('  code/'+script))
        if not logrow.startswith(sha(code)):continue
        scriptlogs[script]=log.name
        for line in lines:
            match=re.match(r'^([_A-Za-z0-9]+\.(?:tsv(?:\.gz)?|parquet)) \(\d+, \d+\)',line)
            if match:
                stagefiles[match.group(1)]=(script,log.name)
    for name,script in [('pseudotime.tsv','fine.R'),('cell_profiles.tsv','cell_profiles.R'),
                        ('anchor_counts.tsv','cell_profiles.R')]:
        stagefiles[name]=(script,scriptlogs[script])
    data=[]
    for path in [*sorted(OUT.iterdir()),*sorted(F.iterdir())]:
        if path.name=='catalog.tsv':continue
        if path.suffix=='.parquet':
            meta=pq.ParquetFile(path).metadata
            rows,ncols=meta.num_rows,meta.num_columns
        elif path.parent==OUT:
            opener=gzip.open if path.suffix=='.gz' else open
            with opener(path,'rt') as f:
                ncols=len(f.readline().rstrip().split('\t'))
                rows=sum(1 for _ in f)
        else:
            rows,ncols=1,1
        assert rows>=1 and ncols>=1 and path.stat().st_size>0
        if path.name=='retained.tsv':
            producer,log='verify.py','verification run'
        elif path.parent==F:
            producer='counterfigure.py' if path.stem=='opposite' else 'figures.py'
            log=scriptlogs[producer]
        else:
            producer,log=stagefiles[path.name]
        data.append(dict(file=path.relative_to(HERE).as_posix(),producer='code/'+producer,log=log,
                 rows=rows,fields=ncols,bytes=path.stat().st_size,sha256=sha(path)))
    write(pd.DataFrame(data),'catalog.tsv')
    print('Table and figure inventory complete. Supported upstream scripts',len(scriptlogs))


if __name__=='__main__':
    versions()
    verify_contrasts()
    verify_models()
    inventory()
    verify_inputs()
    print('Verification complete.')
