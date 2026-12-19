# reviews/final/coordinates/recount.py
"""Reconstruct the ACTUAL and intended autosomal intervals for evoC §102.

Hold the inputs to each historical analysis fixed. Separately allow all
supplied autosomal intervals passing the stated new criterion. Retain
ambiguous labels and absent summit rows in the diagnostic ledger.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from common import W,R,M,E,L,AUTO,COLUMNS,OUT,read,bed,blacklists,overlap_mask,hash_file

DEST=Path(__file__).resolve().parent
A=R/'investigations/assay_model/results'
B=R/'investigations/counts/results'
EARLY=L/'workdir/DPA/early/250823_Bap1_early_K119ub'
INFO=R/'investigations/acquisition/results/tiles.tsv'
PI=E/'data/PI'
GENE=M/'biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz'
fields=['mc','hmc','modc','total_c']
index=[]


def verify(p):
    index.append(dict(path=str(p),sha256=hash_file(p),size=p.stat().st_size))
    return p


def write(t,name):
    t.to_csv(DEST/name,index=False,sep='\t',na_rep='NA',float_format='%.13g',
             compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)


def peaks(age):
    stem='adult/K119ub_fullpeak' if age=='adult' else 'p12/P12_H2AK119ub'
    f=M/'peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt' if age=='adult' else EARLY/'250823_Bap1_early_K119ub_diffbind_results_ap.txt'
    p=read(verify(f))
    assert (p.width==p.Peak_End-p.Peak_Start+1).all()
    assert p[['FDR','Fold']].notna().all().all()
    significant=p.FDR<.05
    assert (((p.Conc_mut-p.Conc_ctrl)*p.Fold)[significant]>0).all()
    use='Peak' if age=='adult' else 'Summit'
    for key,c in zip(COLUMNS,['Chr','Start','End'],strict=True):p[key]=p[use+'_'+c]
    p['Annotation']=np.select([significant&(p.Fold>0),significant&(p.Fold<0)],
                              ['K119ub_Up','K119ub_Down'],default='K119ub_Invariant')
    t=pd.concat([bed(verify(PI/f'{stem}_{i}.bed')).assign(Annotation='K119ub_'+i.capitalize())
                 for i in ['up','down','invariant']],ignore_index=True)
    no=t.chrom.isna()
    assert t.loc[no,COLUMNS].isna().all().all()
    t=t.loc[t.chrom.isin(AUTO)]
    p=p[p.chrom.isin(AUTO)].copy()
    t[['start','end']]=t[['start','end']].astype(int)
    p[['start','end']]=p[['start','end']].astype(int)
    key=COLUMNS+['Annotation']
    if age=='P12':
        # Two different tested full peaks point to the same summit. Both assigned
        # labels are below threshold. No decision here uses a chosen peak effect.
        dup=p[p.duplicated(COLUMNS,keep=False)]
        assert len(dup)==2 and len(t[t.duplicated(COLUMNS,False)])==2
        assert dup.Annotation.eq('K119ub_Invariant').all() and dup.Peak_Start.nunique()==2
        write(dup,'P12_duplicated_summit.tsv')
        p=p.drop_duplicates(key)
        t=t.drop_duplicates(key)
    assert not t.duplicated(COLUMNS).any() and not p.duplicated(COLUMNS).any()
    h=p.merge(t,on=key,how='outer',indicator=True,validate='1:1')
    assert not (h._merge=='right_only').any()
    missing=h[h._merge=='left_only']
    assert missing.Summit_Chr.isna().all() and len(missing)==(17 if age=='adult' else 0)
    if len(missing):write(missing.drop(columns='_merge'),'omitted_adult_peaks.tsv')
    if age=='P12':
        # The DiffBind-derived, separately exported BED preserves the left base.
        b=bed(verify(EARLY/'250823_Bap1_early_K119ub_summits_400bp.bed'))
        assert (b.end-b.start==401).all()
        b.start+=1
        assert len(t.merge(b.drop_duplicates(),on=COLUMNS,validate='1:1'))==len(t)
        assert (t.end-t.start==400).all()
    print('peak source',age,len(t),'autosomal','rows with missing coordinates in PI inputs',no.sum(),
          'additional full peaks without summit',len(missing))
    return t


def genes():
    a=read(verify(GENE))
    a['chrom']='chr'+a.Chromosome.astype(str)
    a=a[a.chrom.isin(AUTO)].rename(columns={'Start':'start','End':'end','Name':'name'})
    a=a[COLUMNS+['name','Annotation']].drop_duplicates().copy()
    a['end']+=1
    g=read(verify(OUT/'genes.tsv.gz'))
    h=a.merge(g[COLUMNS+['gene_id','name']],on=COLUMNS+['name'],how='left',validate='1:1')
    print('supplied gene intervals matched by symbol and all coordinates after restoring final base',h.gene_id.notna().sum(),len(h))
    assert h.gene_id.notna().all()
    h['end']-=1
    return h


def sources(age,kind,allowed,ids):
    path=(B/f'adult_{kind}_records.tsv.gz') if age=='adult' else (A/f'P12_{kind}_counts.tsv.gz')
    prior=read(verify(path))
    names=[f'{code}_{field}' for code in ids for field in fields]
    key=COLUMNS+['Annotation']+(['name'] if kind=='genes' else [])
    assert not prior.duplicated(key).any()
    t=allowed.merge(prior[key+['source_idx','analysis']],on=key,how='outer',validate='1:1',indicator=True)
    print(age,kind,'original rows',len(prior),'in annotation',t._merge.value_counts().to_dict(),flush=True)
    assert t._merge.ne('right_only').all()
    t=t.drop(columns='_merge').sort_values(['source_idx','chrom','start','end']).reset_index(drop=True)
    t['archived']=t.source_idx.notna()
    t['row_id']=np.arange(len(t))
    t['zero_based_start']=t.start-int(kind=='peaks')
    t['exclusive_end']=t.end+int(kind=='genes')
    assert np.array_equal(t.source_idx.dropna(),prior.source_idx)
    require=t[['chrom','zero_based_start','exclusive_end']].set_axis(COLUMNS,axis=1)
    t['eligible_mask']=True
    for mask in blacklists().values(): t.loc[overlap_mask(require,mask),'eligible_mask']=False
    export(t,age,kind)
    return t,prior[names].to_numpy().reshape(len(prior),8,4),names


def export(t,age,kind):
    # Standard BED4 and a separate header-bearing region table following
    # the family's supplied modality input. A gene symbol is not a BED score.
    v=t.assign(chr_num=t.chrom.str[3:].astype(int)).sort_values(['chr_num','zero_based_start','exclusive_end'])
    bed0=v[['chrom','zero_based_start','exclusive_end','Annotation' if kind=='peaks' else 'gene_id']].copy()
    path=DEST/f'{age}_{kind}.bed.gz'
    bed0.to_csv(path,sep='\t',index=False,header=False,compression={'method':'gzip','mtime':0})
    label=(v.chrom+':'+v.zero_based_start.astype(str)+'-'+v.exclusive_end.astype(str)) if kind=='peaks' else v.name
    data=pd.DataFrame(dict(Chromosome=v.chr_num,Start=v.zero_based_start,End=v.exclusive_end,Annotation=v.Annotation,Name=label))
    assert data.notna().all().all()
    write(data,f'{age}_{kind}_regions.tsv.gz')


def analyze(age,allgenes):
    meta=read(verify(B/'adult_samples.tsv' if age=='adult' else A/'P12_samples.tsv'))
    ids=list(meta.sample_id)
    assert list(meta.condition)==['control']*4+['mutant']*4
    study={k:sources(age,k,ref,ids) for k,ref in [('peaks',peaks(age)),('genes',allgenes)]}
    record={k:np.full((len(t),8,4),-1,dtype='i8') for k,(t,_,_) in study.items()}
    for t,_,_ in study.values():
        for col in ['original_sites','corrected_sites','min_depth_original','min_depth_corrected']:t[col]=-1
    conf=read(INFO).set_index('chrom')
    for c in AUTO:
        genome=W/'retained/cg'/f'{c}.npz'
        z=W/'retained/quant'/age/f'{c}.npz'
        assert hash_file(genome)==conf.at[c,'grid'] and hash_file(z)==conf.at[c,age.lower()]
        with np.load(genome) as file:positions=file['pos']
        with np.load(z) as file:
            assert list(file['sample_id'])==ids
            assert list(file['fields'])==['num_mC','num_hmC','num_modC','num_C','num_total']
            x=file['raw'][:,:,:4].astype('i4')
        x[:,:,3]+=x[:,:,2]
        assert np.all(np.diff(positions)>0)
        use=x[:,:,3].sum(1)>=80
        pos=positions[use]
        reads=x[use]
        assert len(reads)==len(pos)
        cum=np.zeros((1+len(pos),8,4),dtype='i8')
        np.cumsum(reads,axis=0,dtype='i8',out=cum[1:])
        for kind,(t,old,names) in study.items():
            v=t[t.chrom==c]
            l,r=pos.searchsorted(v.start),pos.searchsorted(v.end)
            a,b=pos.searchsorted(v.zero_based_start),pos.searchsorted(v.exclusive_end)
            recovered=cum[r]-cum[l]
            corrected=cum[b]-cum[a]
            archived=v.archived.values
            np.testing.assert_array_equal(recovered[archived],old[v.loc[archived,'row_id']])
            affected=((b-a)>(r-l))
            assert (affected==((b-a)-(r-l))).all()
            assert np.array_equal(affected,np.any(recovered!=corrected,axis=(1,2)))
            # This must be the single extra coordinate at the intended end.
            point=(v.zero_based_start if kind=='peaks' else v.end).to_numpy()
            indices=pos.searchsorted(point)
            exact=(indices<len(pos))&(pos[np.minimum(indices,len(pos)-1)]==point)
            np.testing.assert_array_equal(exact,affected)
            np.testing.assert_array_equal((corrected-recovered)[exact],reads[indices[exact]])
            for name,values in [('original_sites',r-l),('corrected_sites',b-a),
                                ('min_depth_original',recovered[:,:,3].min(1)),('min_depth_corrected',corrected[:,:,3].min(1))]:
                t.loc[v.index,name]=values
            record[kind][v.index]=corrected
        print(age,c,'counts and endpoint checks passed',flush=True)
    report=[]
    for kind,(t,old,names) in study.items():
        x=record[kind]
        assert x.min()>=0 and (x[:,:,:2].sum(2)<=x[:,:,2]).all()
        assert (t.original_sites>=0).all()
        t['newly_testable']=(~t.archived)&(t.min_depth_corrected>0)
        t['edge_added']=t.corrected_sites>t.original_sites
        t['eligible']=t.min_depth_corrected>0
        assert (t.loc[t.archived,'min_depth_original']>0).all()
        counts=pd.DataFrame(x.reshape(len(t),-1),columns=names)
        write(pd.concat([t,counts],axis=1),f'{age}_{kind}.tsv.gz')
        print(pd.crosstab(t.archived,[t.min_depth_original>0,t.eligible]))
        for label,j in t.groupby('Annotation'):
            for status,u in j.groupby('archived'):
                report.append(dict(stage=age,unit=kind,category=label,archived=status,n=len(u),
                      original_sites=(u.original_sites>0).sum(),original_covered=(u.min_depth_original>0).sum(),
                      edge_added=u.edge_added.sum(),new_covered=u.eligible.sum(),
                      added_by_edge=((u.min_depth_original==0)&u.eligible).sum(),unmasked=(u.eligible_mask&u.eligible).sum()))
    return report


if __name__=='__main__':
    for f in [INFO,M/'tads/cre_artifact_blacklist.bed',M/'abc/reference/mm10_merged_blacklist.bed',L/'workdir/DPA/ap_ml_diffbind_peaklist_summits_false.R']: verify(f)
    print('pandas',pd.__version__,'numpy',np.__version__)
    allgenes=genes()
    results=analyze('adult',allgenes)+analyze('P12',allgenes)
    table=pd.DataFrame(results)
    print(table.to_string(index=False))
    write(table,'flow.tsv')
    write(pd.DataFrame(index).drop_duplicates(),'inputs.tsv')
