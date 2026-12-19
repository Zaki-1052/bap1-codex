# investigations/cerebellar_dnmt/check.py
"""Independent raw-source, sequence, phenotype and calculation checks."""
import gzip
import hashlib
import io
import json
import openpyxl
import pysam
from study import *
from common import FA


def source():
    # Remap chromosome 10 into the analysis subset by constructing a lookup
    # in the opposite direction from the extraction script. Include inversions.
    lift=W/'retained/ring_dna/chr10_align.tsv.gz'
    md5=read(R/'investigations/ring_dna/results/reciprocal_lift.tsv').query("chr=='chr10'").md5.item()
    with open(lift,'rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==md5
    with np.load(SCRATCH/'chr10.npz') as z:
        counts=z['g'];position=z['pos']
    x=read(lift).set_index('mm10').loc[position]
    forward=x.strand.eq('+')
    mapping=pd.concat([pd.DataFrame(dict(p=x.mm9+1+(~forward),base=np.where(forward,'C','G'),orientation=0)),
                       pd.DataFrame(dict(p=x.mm9+1+forward,base=np.where(forward,'G','C'),orientation=1))]).reset_index()
    assert not mapping.duplicated('p').any()
    assert (~forward).any()
    manifest=read(UP/'gabel_inputs.tsv').iloc[:5]
    tag=W/'downloads/direction'
    book=tag/manifest.paper.iloc[0].split('/')[-1]
    assert hash_file(book)==manifest.hash_paper.iloc[0]
    data=openpyxl.load_workbook(book,read_only=True,data_only=True)
    tab=data['Dnmt3a cKO_Bisulfite-seq_Reads']
    results=[]
    for j,row in manifest.iterrows():
        path=tag/row['name']
        assert hash_file(path)==row.sha256
        with gzip.open(path,'rb') as f:
            raw=b''.join(line for line in f if line.startswith(b'chr10\t'))
        z=read(io.BytesIO(raw),names=['chr','base','p','di','context','beta','m','n'])
        restored=mapping.merge(z,on=['base','p'],how='inner',validate='1:m')
        grouped=restored.groupby(['mm10','orientation'])[['m','n']].sum()
        check=grouped.reindex(pd.MultiIndex.from_product([position,[0,1]]),fill_value=0)
        np.testing.assert_array_equal(check.to_numpy().reshape(-1,2,2),counts[:,j])
        rec=dict(sample=LIBS[j],evaluated_dyads=len(position),mapped_rows=len(restored),
                 measured_strands=len(grouped),inverted_measured=int(grouped.index.get_level_values(0).isin(x.index[~forward]).sum()),
                 plus=int((counts[:,j,0,1]>0).sum()),minus=int((counts[:,j,1,1]>0).sum()))
        if j<4:
            all_chrom=read(path,header=None,usecols=[6,7])
            observed=all_chrom[6].sum()/all_chrom[7].sum()
            expected=tab.cell(j+4,4).value
            assert abs(observed-expected)<5.1e-7
            rec.update(observed=observed,reported=expected,total_m=all_chrom[6].sum(),total_n=all_chrom[7].sum())
        assert rec['inverted_measured']>0
        print(rec)
        results.append(rec)
    write(pd.DataFrame(results),OUT/'source_check.tsv')


def biochemical():
    data=read(R/'investigations/sequence/results/dnmt_tables.tsv')
    row=data.loc[(data.article=='PMC7335073')&data.name.str.contains('MOESM4')].iloc[0]
    path=W/'downloads/sequence'/row['name']
    assert hash_file(path)==row.sha256
    raw=pd.read_excel(path,sheet_name='Activity data',skiprows=4,header=None,usecols=[0,1])
    table=read(OUT/'scores.tsv.gz').set_index('word')
    ac=np.log(raw.set_index(raw[0].str.replace(' ',''))[1].loc[table.index].to_numpy())
    comp=table.index.str.translate(str.maketrans('ACGT','TGCA')).str[::-1]
    a=pd.Series(ac/ac.std(),index=table.index)
    delta=a.to_numpy()-a.loc[comp].to_numpy()
    max_diff=abs(delta-table.A.to_numpy()).max()
    print('raw A minus stored, largest absolute score difference',max_diff)
    assert max_diff<1.e-11
    return table


def panel():
    windows=pd.read_parquet(R/'investigations/acquisition/results/windows.parquet',
        columns=['chrom','start','gain11','loss11','k4_pool','k4_d','ring_pool','ring_d','ac_pool','ac_d'],use_threads=False)
    kr=(windows.k4_pool>=10)&(windows.ring_pool>=10)&(windows.k4_d>.5)&(windows.ring_d>.5)
    low=(windows.ac_pool>=10)&(windows.ac_d<-.5)
    windows['gain']=windows.gain11
    windows['gain_KR']=windows.gain11&kr&~low
    windows['gain_Aclow']=windows.gain11&low&~kr
    windows['loss_Aclow']=windows.loss11&low&~kr
    windows['loss']=windows.loss11
    return windows


def validate():
    tab=biochemical()
    windows=panel()
    outcomes=read(OUT/'splits.tsv.gz').set_index(['mode','group','sample','metric'])['11']
    benchmark={}
    with pysam.FastaFile(str(FA)) as genome:
        for c,d in data():
            local=windows[windows.chrom==c]
            coord=d['pos']//500*500
            for group in ['gain','gain_KR','gain_Aclow','loss','loss_Aclow']:
                sel=np.isin(coord,local.start[local[group]])
                np.testing.assert_array_equal((d['tags'][:,0]&(1<<GROUPS.index(group)))>0,sel)
                if group=='gain':gain=sel
                for j,name in enumerate(LIBS[:4]):
                    raw=d['g'][sel,j]
                    valid=raw[:,:,1].max(axis=1)>0
                    q=raw[valid].astype(float)
                    n=q[:,:,1]
                    n[n==0]=np.nan
                    values=100*np.nanmean(q[:,:,0]/n,axis=1)
                    benchmark.setdefault(('observed',group,name,'T'),[]).append(values)
            # Re-read all 8-mers in the gain check directly from the FASTA.
            p=d['pos'][gain]
            seq=genome.fetch(c).upper()
            motif=[seq[k-3:k+5] for k in p.astype(int)]
            shift=[seq[k+18:k+21]+'CG'+seq[k+23:k+26] for k in p.astype(int)]
            base=tab.loc[motif]
            near=tab.loc[shift]
            np.testing.assert_array_equal(base.code,d['code'][gain])
            np.testing.assert_array_equal(near.code,d['near'][gain])
            x=np.column_stack([np.ones(len(p)),base[['A','B','TM','D1']],near[['A','TM']]])
            for j,name in enumerate(LIBS):
                raw=d['g'][gain,j].astype(float)
                ok=raw[:,:,1].min(axis=1)>0
                q=raw[ok,:,0]/raw[ok,:,1]
                benchmark.setdefault(('paired','gain',name,'A'),[]).append(
                    np.column_stack([x[ok],100*(q[:,0]-q[:,1])]))
                if j>=4:continue
                h=d['he'][gain].astype(float)
                eligible=(raw[:,:,1].max(axis=1)>0)&(h[:,:,:,1].min(axis=(1,2))>0)
                t=h[eligible,:,:,0]/h[eligible,:,:,1]
                ref=t.mean(axis=(1,2))
                arr=raw[eligible]
                den=arr[:,:,1]
                den[den==0]=np.nan
                y=np.nanmean((arr[:,:,0]/den-ref[:,None])*[200,-200],axis=1)
                benchmark.setdefault(('He','gain',name,'A'),[]).append(np.column_stack([x[eligible],y]))
            print('checked',c)
    tests=[]
    for key,values in benchmark.items():
        mode,group,sample,metric=key
        a=np.concatenate(values)
        if metric=='T':
            direct=a.mean()
        else:
            fit,_,rank,_=np.linalg.lstsq(a[:,:-1],a[:,-1],rcond=None)
            assert rank==7
            direct=fit[1]
        stored=outcomes.loc[key]
        np.testing.assert_allclose(direct,stored,atol=1.e-7,rtol=0)
        tests.append(dict(mode=mode,group=group,sample=sample,metric=metric,n=len(a),direct=direct,stored=stored,
                          absolute_difference=abs(direct-stored)))
    checks=pd.DataFrame(tests)
    write(checks,OUT/'replication.tsv')
    print(checks.to_string(index=False))



def motif_validation():
    # Repeat the matched A and T estimates via an independent representation.
    # Each motif occurs in both its written and reverse-complemented direction.
    # Symmetry permits an intercept in this regression on the expanded table.
    tab=read(OUT/'scores.tsv.gz').set_index('code')
    pieces=[]
    for c,d in data():
        valid=(d['he'][:,:,:,1]>0).all((1,2))
        sel=valid&((d['tags']&2)>0).any(1)
        m,n=d['g'][sel,:4].transpose(3,0,1,2)
        i,j,k=np.nonzero(n)
        ref=d['he'][sel][i]
        t=100*(ref[:,:,:,0]/ref[:,:,:,1]).mean(axis=(1,2))
        code=d['code'][sel][i]
        word=np.where(k==0,code,tab.comp.to_numpy()[code])
        y=100.*m[i,j,k]/n[i,j,k]
        parts=pd.DataFrame(dict(code=word,j=j,adjusted=y-t,T=y))
        parts[SCREENS]=d['tags'][sel][i]&2
        pieces.append(parts)
    sparse=pd.concat(pieces)
    truth=read(OUT/'balanced_effects.tsv.gz').query("match=='gain' and method=='motif'").set_index(['sample','metric'])
    tests=[]
    for s in SCREENS:
        obs=sparse[sparse[s]>0]
        by=obs.groupby(['code','j'])
        qty=by.size().unstack().reindex(tab.index).fillna(0).min(axis=1)
        rc=tab.comp.to_numpy()
        wt=np.minimum(qty.to_numpy(),qty.to_numpy()[rc])
        keep=(wt>0)&(rc!=tab.index)
        for j,name in enumerate(LIBS[:4]):
            x=tab.loc[keep,['A','B','TM','D1']].to_numpy()
            x=np.column_stack([np.ones(len(x)),x])
            t=by['T'].mean().unstack().reindex(tab.index)[j].to_numpy()[keep]
            y=by.adjusted.mean().unstack().reindex(tab.index)[j].to_numpy()[keep]
            root=np.sqrt(wt[keep])
            # Fitting twice the centered strand mean on both orientations
            # gives the difference between orientation means per unit score.
            fit=np.linalg.lstsq(x*root[:,None],2*y*root,rcond=None)[0]
            tests.append(dict(sample=name,screen=s,A=fit[1],T=np.average(t,weights=wt[keep]),
                              mass=int(wt[keep].sum())))
    result=pd.DataFrame(tests)
    for name,values in result.groupby('sample'):
        for k in ['A','T']:
            np.testing.assert_allclose(values[k].mean(),truth.at[(name,k),'value'],atol=1.e-7,rtol=0)
    write(result,OUT/'motif_check.tsv')
    print(result.to_string(index=False))


if __name__=='__main__':
    print('pysam',pysam.__version__,'openpyxl',openpyxl.__version__)
    source()
    validate()
    motif_validation()
