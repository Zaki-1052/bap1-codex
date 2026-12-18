# investigations/architecture/code/boundary_checks.py
"""Check inferred S6 assignments against local continuity and molecular outcomes."""
from boundary import *
def main():
    name=read('recovered_boundaries.tsv.gz').rename(columns={'chromosome':'chrom','start (bp)':'start','end (bp)':'end'})
    raw=pd.read_parquet(W/'s6.parquet',use_threads=False)
    for k in ['S1','S2','S3','S4','S5']:
        name['old_'+k]=raw['cerebellar granule cell stage '+k+' boundary probability'].to_numpy()[name.locus_row_excel-2]
    name=name.sort_values(['chrom','start'])
    rows=[]
    for label in ['S1','S2','S3','S4','S5','delta']:
        for stage in ['','old_']:
            v=name[stage+label] if label!='delta' else name[stage+'S4']-name[stage+'S2']
            j=(name.chrom==name.chrom.shift(-1))&(name.start+25000==name.start.shift(-1))
            rows.append([label,stage or 'recovered',j.sum(),v[j].corr(v.shift(-1)[j])])
    print(rows)
    write(pd.DataFrame(rows,columns=['score','assignment','neighbors','r']),'boundary_continuity.tsv')
    for c,pos in [('chr5',131987500),('chr16',34287500),('chr4',104512500),('chr15',103287500)]:
        peak=name[(name.chrom==c)&((name.start+12500-pos).abs()<=4000000)].nlargest(1,'chi-squared').iloc[0]
        print(c,'S23B center',pos,'peak',peak.start+12500,'score',peak["chi-squared"])
    src=pd.read_parquet(WORK/'retained/contacts/multi25.parquet',use_threads=False)
    data=name.merge(src[src.clean],on=['chrom','start','end'],validate='1:1')
    index=centered(data,data.start)
    ref=read('wide_profiles.tsv.gz').set_index('index')
    data['region']=ref.mature.reindex(index).to_numpy()
    data=data[data.region.notna()&(data.ncg>=100)].copy()
    print('matched',len(data))
    samp=read('omics_tracks.tsv')
    cols={}
    for k in ('hmc','mc','total','fraction','ub','ac','me3'):
        tracks=samp[samp.mark==k]
        groups=[]
        for t in ('P12','adult'):
            for g in ('ctrl','mut'):
                sel=tracks[(tracks.stage==t)&(tracks.condition==g)].track
                raw_signal=data[sel].to_numpy()
                if k in ('ub','ac','me3'):
                    raw_signal=rankdata(raw_signal,axis=0)*100/len(data)
                else:raw_signal*=100
                groups.append(raw_signal)
        cols[k]=groups
    cols['pc']=np.split(data[LIB].to_numpy(),4,axis=1)
    rows=[]
    x=z((data.S4-data.S2).to_numpy())
    for model,ctrl in [('none',None),('regional',np.column_stack([z((data.S4+data.S2).to_numpy()),z(data.region.to_numpy()),pd.get_dummies(data.chrom,drop_first=True,dtype=float)]))]:
        for k,groups in cols.items():
            ok=np.isfinite(np.column_stack(groups)).all(axis=1)
            y=[residual(g[ok],ctrl[ok] if ctrl is not None else None) for g in groups]
            pred=residual(x[ok],ctrl[ok] if ctrl is not None else None)
            mean=np.column_stack([g.mean(axis=1) for g in y])
            scores=[slope(pred,g) for g in y]
            ch=chromstats(data.chrom.to_numpy()[ok],pred,mean@np.stack(list(CON.values())).T)
            for i,(contrast,c) in enumerate(CON.items()):
                rows.append(dict(model=model,measure=k,contrast=contrast,bins=ok.sum(),r=np.mean(z(pred)*z(mean@c)),
                                 **welch(scores,c),**ch.iloc[i].to_dict()))
    write(pd.DataFrame(rows),'boundary_molecular.tsv')
if __name__=='__main__':main()
