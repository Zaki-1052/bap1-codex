# investigations/masking/landmarks.py
"""Count the same external landmarks on each reference, holding libraries fixed."""
from comparison import read_data,AC,R,W,AUTO,RESULT,META,GROUPS,hash_file,read,write,Path,pd,np,ArgumentParser
import json

INV=R/'investigations'
MEASURES=['proper','q30','unique','short','nucleosomal','long']
BASES=['Late','Early','R_gain','R_below','R_gain_distal','R_below_distal',
       'Ub_gain','Ub_loss','Ub_both','Ub_both_Ac','Ub_both_noAc']
PAIRS=[('Late','Early'),('R_gain','R_below'),('R_gain_distal','R_below_distal'),
       ('Ub_gain','Ub_loss'),('Ub_both_Ac','Ub_both_noAc')]


def loci():
    path=RESULT/'locus_mask.parquet'
    x=pd.read_parquet(path,use_threads=False)
    x=x[x.source.isin(['frank','ring','ub'])].reset_index(drop=True)
    assert x.selected.all() and x.chrom.isin(AUTO).all()
    grid=['source','row','chrom','center']
    ri=x[x.source=='ring']
    key=pd.Series(ri.index,index=pd.MultiIndex.from_frame(ri[grid]))
    assert key.index.is_unique
    study=AC/'results/ring_early_only.parquet'
    sites=pd.read_parquet(study,use_threads=False)
    sel=(x.source=='ub')&(x.direction=='gain')
    both=sel&x.ring_direction.eq('gain')
    print('Panel',len(x),path,hash_file(path),study,hash_file(study),flush=True)
    features=W/'retained/ring_dna/properties.parquet'
    print('Control H3K27ac criterion',features,hash_file(features),flush=True)
    atlas=pd.read_parquet(features,columns=['panel','row','center','chrom','ctrl_ac'],use_threads=False)
    assert atlas.ctrl_ac.notna().all() and atlas.ctrl_ac.dtype==bool
    ctrl=atlas[atlas.panel=='ub'].set_index('row')
    u=x[x.source=='ub']
    comp=ctrl.loc[u.row]
    np.testing.assert_array_equal(comp.center,u.center)
    np.testing.assert_array_equal(comp.chrom,u.chrom)
    positive=np.zeros(len(x),dtype=bool)
    positive[u.index]=comp.ctrl_ac.to_numpy(bool)
    static={'Late':np.flatnonzero((x.source=='frank')&(x.direction=='Late')),
            'Early':np.flatnonzero((x.source=='frank')&(x.direction=='Early')),
            'Ub_gain':np.flatnonzero(sel),'Ub_loss':np.flatnonzero((x.source=='ub')&(x.direction=='loss')),
            'Ub_both':np.flatnonzero(both),'Ub_both_Ac':np.flatnonzero(both&positive),
            'Ub_both_noAc':np.flatnonzero(both&~positive)}
    assert [len(k) for k in static.values()]==[5524,4986,15567,4864,484,100,384]
    sets={}
    for (e,a),z in sites.groupby(['early','late']):
        current=static.copy()
        for arm,p in z.groupby('group'):
            sub=p.rename(columns={'panel':'source'})
            pos=key.loc[pd.MultiIndex.from_frame(sub[grid])].to_numpy()
            assert len(pos)==len(set(pos))
            assert x.iloc[pos].direction.eq('gain' if arm=='R_gain' else 'other').all()
            current[arm]=pos
            current[arm+'_distal']=pos[p.distal]
        assert set(current)==set(BASES)
        assert 143<=len(current['R_gain'])<=145
        sets[str(e)+str(a)]=current
    assert len(sets)==4
    return x,sets


def counts(r,x):
    path=Path(r.path)
    if path.is_relative_to('/data2/codex/work'):path=W/path.relative_to('/data2/codex/work')
    assert hash_file(path)==r.source
    z=pd.read_parquet(path,columns=['ch','left','span','mapq'],use_threads=False)
    assert z.ch.is_monotonic_increasing and len(z)==r.autosomes
    hits=np.zeros((len(x),len(MEASURES),2),dtype='i4')
    parts=np.searchsorted(z.ch,np.arange(1,21))
    check=np.zeros(len(MEASURES),dtype='i8')
    for j,c in enumerate(AUTO):
        rows=np.flatnonzero(x.chrom.eq(c))
        q=x.center.to_numpy()[rows].astype('i8')
        u=z.iloc[parts[j]:parts[j+1]]
        assert u.ch.eq(j+1).all()
        pos=u.left.to_numpy('i8')+(u.span.to_numpy('i8')-1)//2
        length=u.span.to_numpy('i4')
        good=u.mapq.ge(30)
        keep=np.zeros(len(u),bool)
        keep[u[good].drop_duplicates(['left','span']).index-u.index[0]]=True
        masks=[np.ones(len(u),bool),good.to_numpy(),keep,keep&(length<100),
               keep&(length>=100)&(length<180),keep&(length>=180)]
        for i,mask in enumerate(masks):
            a=np.sort(pos[mask])
            check[i]+=len(a)
            center=a.searchsorted(q+501)-a.searchsorted(q-500)
            total=a.searchsorted(q+2001)-a.searchsorted(q-2000)
            hits[rows,i,:]=np.column_stack([center,total-center])
            if i==2:
                k=np.argmax(center)
                np.testing.assert_array_equal(hits[rows[k],i],[np.count_nonzero(abs(a-q[k])<=500),
                    np.count_nonzero((abs(a-q[k])>500)&(abs(a-q[k])<=2000))])
    np.testing.assert_array_equal(check,[getattr(r,k) for k in MEASURES])
    np.testing.assert_array_equal(hits[:,2,:],hits[:,3:,:].sum(1))
    return hits,check


def inspect_tracks(tag):
    """Check within-genotype H2AK119ub library identities at all DNA study windows."""
    idx,m,values=next(read_data(tag))
    assert tag=='ub_6' and idx=='lab' and len(m)==12
    profiles=[]
    tracks=[]
    for r in m.itertuples():
        suffix=('ctrl' if r.condition=='control' else 'mut')+'_all_'+r.label[-1]
        tracks.append('adult_ub_'+suffix)
        file=W/'retained/acquisition/covariates'/(tracks[-1]+'.npy')
        desc=json.loads(file.with_suffix('.json').read_text())
        assert desc['track']==tracks[-1] and desc['output']==hash_file(file)
        profiles.append(np.load(file)[:,1])
    signals=np.stack(profiles,axis=-1).astype(float)
    z=pd.read_parquet(W/'retained/acquisition/full_panel.parquet',columns=['ub_c','ub_d'],use_threads=False)
    c,t=np.log2(signals+1).reshape(-1,2,6).mean(2).T
    np.testing.assert_allclose(c,z.ub_c,atol=1.e-7)
    np.testing.assert_allclose(t-c,z.ub_d,atol=1.e-7)
    def centered(a):
        v=np.log1p(a/a.mean(0))
        return v-v.mean(axis=1,keepdims=True)
    rows=[]
    for col,name in enumerate(['unique','q30']):
        for ids in [np.arange(6),np.arange(6,12)]:
            h=centered(values[:,1,col,ids])
            b=centered(signals[:,ids])
            s=np.corrcoef(h.T,b.T)[:6,6:]
            for j,k in enumerate(ids):
                for j2,k2 in enumerate(ids):
                    rows.append(dict(method=name,sample=m.run[k],label=m.label[k],track=tracks[k2],
                             expected=k==k2,correlation=s[j,j2],best=(j2==np.argmax(s[j]))))
    table=pd.DataFrame(rows)
    print(table[table.best].to_string(index=False),flush=True)
    write(table,RESULT/'read_identity.tsv')


def run(tag):
    x,groups=loci()
    meta=read(RESULT/f'paired_counts_{tag}.tsv')
    sig=read(META/'public_metadata.tsv').set_index('run_accession')
    if tag=='ub_6':inspect_tracks(tag)
    observed=[]
    for r in meta.itertuples():
        hits,den=counts(r,x)
        rows=[]
        day=sig.loc[r.run,'collection_date'] if tag!='normal' else r.condition
        for screen,sets in groups.items():
            for g,ix in sets.items():
                totals=hits[ix].sum(0)
                for j,method in enumerate(MEASURES):
                    a,b=totals[j]
                    assert a>0 and b>0
                    rows.append(dict(run=r.run,label=r.label,collection=day,reference=r.index,condition=r.condition,
                             screen=screen,group=g,n=len(ix),method=method,library=den[j],center=int(a),flank=int(b),
                             signal=np.log2((a/len(ix))*1.e6/den[j]),local=np.log2((a/1001)/(b/3000))))
        print('verified',r.run,r.index,den,flush=True)
        observed.extend(rows)
    d=pd.DataFrame(observed)
    if tag=='ac_2':
        s=read(META/'H3K27acLate_ratios.tsv.gz')
        known=s[(s.numerator=='FrankLate')&(s.denominator=='FrankEarly')&(s.metric=='core_ratio')].set_index(['sample','method'])
        for r in d.query("reference=='lab' and screen=='11' and group in ['Late','Early']").itertuples():
            src=known.loc[(r.label,r.method)]
            j=0 if r.group=='Late' else 1
            np.testing.assert_allclose([r.center/r.n,r.flank/r.n],src[['ab'[j],'cd'[j]]].to_numpy(float))
        print('verified all 96 original marker means for the two-pair AC comparison',flush=True)
    write(d,RESULT/f'landmarks_{tag}_counts.tsv.gz')
    by=['run','label','collection','reference','condition','group','method']
    summary=d.groupby(by,sort=False,as_index=False).agg(signal=('signal','mean'),local=('local','mean'),n=('screen','size'))
    assert summary.n.eq(4).all()
    k=[u for u in by if u!='group']
    q=summary.set_index(k)
    tabs=[summary]
    for a,b in PAIRS:
        ta,tb=[q[q.group==group].sort_index() for group in [a,b]]
        assert ta.index.equals(tb.index)
        z=ta[['signal','local']]-tb[['signal','local']]
        z['group']=a+'_vs_'+b
        z['n']=4
        tabs.append(z.reset_index())
    libs=pd.concat(tabs,ignore_index=True)
    write(libs,RESULT/f'landmarks_{tag}_libraries.tsv.gz')
    effects=[]
    for labels,v in libs.groupby(['reference','group','method']):
        sample=v.condition.isin(['P94','mutant'])
        assert sample.sum()*2==len(v)
        a=v.loc[sample,['signal','local']].mean()
        b=v.loc[~sample,['signal','local']].mean()
        effects.append(dict(zip(['reference','group','method'],labels),n=sample.sum(),signal=a.signal-b.signal,
                        local=a.local-b.local))
        if tag!='normal':assert v.groupby('collection').condition.nunique().eq(2).all()
    out=pd.DataFrame(effects)
    write(out,RESULT/f'landmarks_{tag}_effects.tsv')
    print(out[out.method.eq('unique')].pivot(index='group',columns='reference',values=['signal','local']).round(4).to_string())


if __name__=='__main__':
    opt=ArgumentParser()
    opt.add_argument('tag',choices=GROUPS)
    run(opt.parse_args().tag)
