# investigations/four_dna/match.py
"""Four-arm reweighting with separate DNA pools for design and evaluation."""
import json
import sys
from time import monotonic
from inputs import A,ARMS,B,COLS,I,P,R,RNA,T,digest,np,os,pd,read,roster,save

sys.path.insert(0,str(P.parent/'code'))
from cross_design import balance, NoSupport

ANALYSES={
    'main':('main',['window'],['original','dna','squares']),
    'genes':('genes',['window'],['original','dna','squares']),
    'sides':('main',['window','tile'],['dna','squares']),
    'remote':('genes',['window','tile','distant_body'],['dna','squares','tri','rna']),
    'body':('genes',['window','gene'],['dna']),
}
GENE_COMMON=['ub_c','ub_d','ac_c','ac_d','atac_c','hidden','gc','lnref','baseline_k',
             'baseline_m','gene_control','gene_pos','ln_gene_length']
TRAIN=[0,1,3]
HELD=[2,4,5,6]


def data(frame, key):
    if key=='tile':
        z=pd.read_parquet(T/'tile.parquet',use_threads=False)
        z=z.loc[z.tile_ok]
    else:
        z=pd.read_parquet(I/'four_dna.parquet',use_threads=False)
        z=z[(z.scope==key)&(z.n>0)&~(z.gap|z.cre|z.artifact)]
    assert z.landmark.is_unique
    return z.set_index('landmark').reindex(frame.landmark)


def measurements(frame, names):
    records={k:data(frame,k) for k in names}
    ok=np.all([a.n.notna().to_numpy() for a in records.values()],axis=0)
    t=frame.loc[ok].reset_index(drop=True)
    obs={}
    for key,df in records.items():
        u=df.loc[ok]
        assert np.array_equal(u.chrom,t.chrom) and np.array_equal(u.index,t.landmark)
        obs[key]=u[COLS].to_numpy().reshape(-1,16,3)
        assert np.isfinite(obs[key]).all()
        t['n_'+key]=u.n.to_numpy(dtype=int)
    assert t.chrom.nunique()==19
    return t,ok,obs


def expression(t):
    names=[f'RNAseqLate{g}{n}' for g in ['Ctrl','Mut'] for n in range(1,8)]
    samples=read(RNA/'public_rnaseq_biology.tsv').set_index('public_name').loc[names]
    assert samples.stage.eq('adult').all() and samples.condition.tolist()==['ctrl']*7+['mut']*7
    counts=read(RNA/'salmon_joint_unadjusted_normalized_counts.tsv').set_index('gene_id')
    score=np.log2(counts.loc[t.id10,samples.accession].to_numpy()+.5).reshape(len(t),2,7)
    assert np.isfinite(score).all()
    return score


def design(panel,frame):
    meta=json.loads((B/'meta.json').read_text())
    common=meta['common'] if panel=='main' else GENE_COMMON
    d=pd.read_parquet(B/'d.parquet',use_threads=False)
    with np.load(B/'arrays.npz',allow_pickle=False) as z:
        for key in ['landmark','chrom','center']:
            np.testing.assert_array_equal(z[key],d[key])
        ix=pd.Index(d.landmark).get_indexer(frame.landmark)
        assert ix.min()>=0 and np.array_equal(d.center.values[ix],frame.center)
        m,k,tri=[z[n][ix] for n in ['m','k','k36me3']]
    x=d.iloc[ix].reset_index(drop=True)
    x['tri_c']=tri[:,0].mean(1)
    x['tri_d']=(tri[:,1]-tri[:,0]).mean(1)
    if panel=='genes':
        h=read(P/'methyl_disjoint_genes.tsv').set_index('landmark').loc[frame.landmark]
        np.testing.assert_array_equal(h.id10,frame.id10)
        score=expression(frame)
        np.testing.assert_allclose(h.gene_control,score[:,0,TRAIN].mean(1),atol=1e-10)
        x['gene_control']=h.gene_control.values
        x['gene_pos']=h.pos.values
        x['ln_gene_length']=np.log(h.length.values)
        x['training_rna']=(score[:,1,TRAIN]-score[:,0,TRAIN]).mean(1)
        x['held_rna']=(score[:,1,HELD]-score[:,0,HELD]).mean(1)
    else:
        follow=pd.read_parquet(B/'follow.parquet',use_threads=False)
        x['held_rna']=follow.held_rna_broad.to_numpy()[ix]
    rotations=read(P/f'methyl_disjoint_{panel}_balance.tsv')
    src=read(B/'rotations.tsv')
    pd.testing.assert_frame_equal(rotations[src.columns[:-2]],src.iloc[:,:-2])
    assert len(src)==288 and not src.duplicated(['split','fold']).any()
    assert meta['arms']==ARMS and meta['group_order']==['ctrl','mut']
    return x,m,k,rotations,common,meta


def partition(r,m,k):
    mi,ki,base,held=[np.array(field.split(','),dtype=int)-1 for field in
                     (r.choose_m,r.choose_k,r.baseline_k_ids,r.verify_k)]
    mb,mh=r.baseline_m_id-1,r.verify_m-1
    assert sorted([*mi,mb,mh])==list(range(4)) and sorted([*ki,*base,*held])==list(range(6))
    msel=m[:,1,mi].mean(1)-m[:,0,mi].mean(1)
    ksel=(k[:,1,ki]-k[:,0,ki]).mean(1)
    np.testing.assert_allclose([np.median(msel),np.median(ksel)],[r.threshold_m,r.threshold_k],atol=1e-12)
    groups=2*(msel>np.median(msel)).astype(int)+(ksel>np.median(ksel)).astype(int)
    features=dict(selected_m=msel,selected_k=ksel,selected_m_sq=msel**2,selected_k_sq=ksel**2,
                  baseline_m=m[:,0,mb],baseline_k=k[:,0,base].mean(1),
                  checked_m=m[:,1,mh]-m[:,0,mh], checked_k=(k[:,1,held]-k[:,0,held]).mean(1),
                  held_control_m=m[:,0,mh],held_control_k=k[:,0,held].mean(1))
    return groups,features,3 in base


def adjustment(dna, train, model):
    # Only control suffix/batch 'train' contributes DNA covariates. A total
    # plus H balance nearly also balances M because untyped calls are rare.
    extra={}
    if model!='original':
        for band,arr in dna.items():
            for stage,left in [('early',0),('adult',8)]:
                for idx,form in [(0,'T'),(2,'H')]:
                    key=f'{band}_{stage}_{form}'
                    extra[key]=arr[:,left+train-1:left+4:2,idx].mean(1)
                    if model=='squares':
                        extra[key+'_sq']=extra[key]**2
    add=[]
    if model in ['tri','rna']:
        add=['tri_c','tri_d','tri_c_sq','tri_d_sq']
    if model=='rna':
        add+=['training_rna']
    return extra,add


def fit(name,model,subset=None):
    panel,regions,_=ANALYSES[name]
    full=roster(panel)
    t,valid,dna=measurements(full,regions)
    if subset is not None:
        assert name=="sides" and subset in ["solo","nearby"] and model=="dna"
        tile=data(t,"tile")
        included=tile.isolated.eq(subset=="solo").to_numpy()
        valid[valid]=included
        t=t[included].reset_index(drop=True)
        dna={band:values[included] for band,values in dna.items()}
        name=subset
    x,m,k,rotations,common,meta=design(panel,full)
    x=x.loc[valid].reset_index(drop=True)
    for col in ['tri_c','tri_d']:
        x[col+'_sq']=x[col]**2
    minimum=40 if panel=='main' else 20
    fits=[]; checks=[]
    schemes=[1] if model=='original' else [1,2]
    weights=np.zeros((len(schemes),288,len(t),4))
    accepted=np.ones(288,dtype=bool)
    restricted=np.zeros(288,dtype=bool)
    extra={}
    for train in schemes:
        covars,add=adjustment(dna,train,model)
        extra[train]=pd.DataFrame(covars,index=x.index)
    fields=common+list(extra[1])+add
    probes=['checked_m','checked_k','held_control_m','held_control_k','tri_c','tri_d','held_rna']
    if panel=='genes':
        probes+=['training_rna']
    mutable=['selected_m','selected_k','selected_m_sq','selected_k_sq','baseline_m','baseline_k']
    static=[c for c in set(fields+probes)-set(mutable)-set(extra[1]) if c in x.columns]
    mats=[pd.concat([x[sorted(static)],extra[train]],axis=1) for train in schemes]
    print(name,model,len(t),fields,flush=True)
    start=monotonic()
    for j,r in enumerate(rotations.itertuples()):
        groups,terms,restricted[j]=partition(r,m,k)
        group=groups[valid]
        for train,mat in zip(schemes,mats):
            for key,values in terms.items():
                mat[key]=values[valid]
            row=dict(rotation=j,split=r.split,fold=r.fold,train=train,without_S8=restricted[j])
            try:
                a=balance(mat,group,common=fields,within_u=meta['within_u'],
                          within_k=meta['within_k'],min_ess=minimum)
            except NoSupport as why:
                accepted[j]=False
                fits.append(dict(**row,error=str(why)))
                print('No support',row,str(why),flush=True)
                continue
            fits.append(dict(**row,error='',**a.status))
            weights[train-1,j]=w=a.weights
            arr=w.T @ mat[probes].to_numpy(float)
            for z,arm in enumerate(ARMS):
                checks.append(dict(**row,arm=arm,n=(group==z).sum(),
                            ess=1./(w[:,z]@w[:,z]),**dict(zip(probes,arr[z]))))
        if (j+1)%36==0:
            print(j+1,round(monotonic()-start,1),'seconds',accepted[:j+1].sum(),'supported',flush=True)
    prefix=f'{name}_{model}'
    save(fits,prefix+'_fits.tsv.gz')
    save(checks,prefix+'_checks.tsv.gz')
    assert accepted.any() and restricted.sum()==96
    saved=[]
    for rule,which in [('all',accepted),('no_S8',restricted&accepted)]:
        if not which.any():
            continue
        for tr in schemes:
            average=weights[tr-1,which].mean(axis=0)
            np.testing.assert_allclose(average.sum(0),1,atol=1.e-10)
            if model=='original' and rule=='all':
                assert accepted.all()
                delta=abs(average-t[ARMS].values).max()
                print('max difference original',delta,flush=True)
                assert delta<1e-9
            saved.append(pd.DataFrame(average,columns=ARMS).assign(
                    landmark=t.landmark,train=tr,policy=rule,rotations=which.sum()))
    pd.concat(saved,ignore_index=True).to_parquet(T/(prefix+'_weights.parquet'),index=False)
    print(prefix,'done',len(t),accepted.sum(),restricted[accepted].sum(),flush=True)


if __name__=='__main__':
    for row in read(T/'sources.tsv').itertuples():
        assert digest(R/row.path)==row.sha256,row.path
    for part in os.environ['PARTS'].split():
        case,model=part.split('/')
        assert model in ANALYSES[case][2]
        fit(case,model)
