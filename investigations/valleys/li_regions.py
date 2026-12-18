# investigations/valleys/li_regions.py
"""Check GEO BED coordinates against the printed supplements, mm10 sequence and the actual allC samples."""
from li_matrix import *
from li_sources import DOWN
import openpyxl

FILES=[
  ('P39_cKO_hypo','MethylCseq_P39_Dnmt3aCKO_vs_Control_CG_DMR_delta0.3_cKO_hypo',3,1),
  ('P0_to_P39_up','MethylCseq_P0_Control_vs_P39_Control_CG_DMR_delta0.3_P0_Control_hypo',3,2),
  ('P0_to_P39_down','MethylCseq_P0_Control_vs_P39_Control_CG_DMR_delta0.3_P39_Control_hypo',3,3),
  ('P39_me3_gain','ChIPseq_differential_H3K27me3_P39_Dnmt3aCKO_vs_P39_Control_up',7,1),
  ('P39_control_valley','MethylCseq_P39_Control_DMVs',10,1),
  ('P39_cKO_valley','MethylCseq_P39_Dnmt3aCKO_DMVs',10,2),
  ('P0_control_valley','MethylCseq_P0_Control_DMVs',10,3),
  ('P0_cKO_valley','MethylCseq_P0_Dnmt3aCKO_DMVs',10,4)]


def load_files(label,base,k,i):
    check=read(OTHER/'li_regions_bed.tsv').set_index('file')
    sheets=read(OTHER/'external_files.tsv').set_index('file')
    f=DOWN/f'GSE141587_{base}.bed.gz'
    assert hash_file(f)==check.loc[f.name,'sha256']
    bed=read(f,header=None,names=COLUMNS+['name'],usecols=range(4))
    assert not bed[COLUMNS].duplicated().any() and (bed.start>=0).all() and (bed.end>bed.start).all()
    path=DOWN/f'elife-66909-supp{k}.xlsx'
    assert hash_file(path)==sheets.loc[path.name,'sha256']
    wb=openpyxl.load_workbook(path,read_only=True,data_only=True)
    ws=wb.worksheets[i]
    x=pd.DataFrame(ws.iter_rows(min_row=2,max_col=4,values_only=True),columns=COLUMNS+['name'])
    wb.close()
    assert len(x)==len(bed)
    b=pd.MultiIndex.from_frame(bed[COLUMNS])
    y=pd.MultiIndex.from_frame(x[COLUMNS])
    same=b.intersection(y)
    print(label,len(bed),len(same),len(bed[bed.chrom.isin(AUTO)]),flush=True)
    if len(same)!=len(y):raise ValueError(('differences in supplement',len(same),len(y)))
    out=bed[bed.chrom.isin(AUTO)].reset_index(drop=True)
    return out,dict(label=label,GEO=f.name,publication=path.name,sheet=ws.title,identical_coordinates=len(same),
             original=len(x),autosomes=len(out),names_equal=int(bed.set_index(COLUMNS).loc[y,'name'].eq(x.set_index(COLUMNS).name).sum()))


def ends(name,x):
    result=[]
    for c,q in x.groupby('chrom'):
        ref=np.load(C/f'{c}.npz')['pos']
        for key,coordinate in [('first',q.start),('last',q.end-1)]:
            a=coordinate.to_numpy()
            i=ref.searchsorted(a,side='right')-1
            offset=a-ref[i]
            ok=(i>=0)&np.isin(offset,[0,1])
            result.append(dict(label=name,chrom=c,end=key,n=len(a),matched=int(ok.sum()),
                               forward=int((ok&(offset==0)).sum()),reverse=int((ok&(offset==1)).sum())))
    return result


def compare_levels(x):
    # GEO reports rounded CG values. The deposited allC-based arrays merge both strands.
    # A DMR beginning or ending on only one strand can include a partner outside the BED.
    raw=x.name.str.split('|',expand=True)
    assert raw.shape[1]==4
    d=x[COLUMNS].copy().assign(author_wt=raw[3].astype(float),author_mut=raw[2].astype(float))
    assert (d.author_wt-d.author_mut).min()>=.298
    samples=public('P39')
    parts=[]
    for c,v in d.groupby('chrom'):
        pos=np.load(C/f'{c}.npz')['pos']
        samples_by=[]
        for s in samples.gsm:
            with np.load(RING/'li'/f'{s}.npz') as f:a=f[c]
            assert len(a)==len(pos)
            samples_by.append(a)
        pooled=np.stack(samples_by,axis=1).reshape(len(pos),2,2,2).sum(2)
        cum=np.zeros((len(pos)+1,2,2),dtype='i8')
        np.cumsum(pooled,axis=0,dtype='i8',out=cum[1:])
        # Include both partners of all named CpGs, acknowledging that one strand may extend by 1 bp.
        i=pos.searchsorted(v.start-1)
        j=pos.searchsorted(v.end)
        table=cum[j]-cum[i]
        assert np.all(table[:,:,1]>0)
        rates=table[:,:,0]/table[:,:,1]
        parts.append(v.assign(recalc_wt=rates[:,0],recalc_mut=rates[:,1],cg=j-i))
    y=pd.concat(parts,ignore_index=True)
    y['author_delta']=y.author_mut-y.author_wt
    y['recalc_delta']=y.recalc_mut-y.recalc_wt
    pairs=[]
    for label in ['wt','mut','delta']:
        a=y['author_'+label];b=y['recalc_'+label]
        error=(a-b).abs()
        pairs.append(dict(level=label,n=len(y),mean_source=a.mean(),mean_both_strands=b.mean(),pearson=a.corr(b),
                 abs_median=error.median(),abs_99=error.quantile(.99),above_05=(error>.05).sum(),
                 above_10=(error>.10).sum(),min_recalc=b.min(),max_recalc=b.max()))
    z=pd.DataFrame(pairs)
    print(z.round(5).to_string(index=False))
    write(z,TAB/'li_reported_levels.tsv')
    write(y.nlargest(50,'recalc_delta'),TAB/'li_weakest.tsv')
    return y


def main():
    x=read(OTHER/'anchors.tsv.gz')[['panel','row','chrom','center']]
    stats=[];qc=[]
    for label,base,k,i in FILES:
        d,row=load_files(label,base,k,i)
        stats.append(row)
        if k==3:qc.extend(ends(label,d))
        x[label]=overlap_mask(x.assign(start=x.center,end=x.center+1),d)
        x[label+'_401']=overlap_mask(x.assign(start=x.center-200,end=x.center+201),d)
        if label=='P39_cKO_hypo':raw=d
    write(pd.DataFrame(stats),TAB/'li_supplement_check.tsv')
    z=pd.DataFrame(qc)
    write(z,TAB/'li_dmr_ends.tsv')
    print(z.groupby(['label','end']).sum(numeric_only=True))
    y=compare_levels(raw)
    write(x,TAB/'li_labels.tsv.gz')
    print(x.drop(columns=['chrom','center','row']).groupby('panel').sum().to_string())


if __name__=='__main__':main()
