# investigations/long_genes/reference.py
"""Check independently purified adult granule data and align a single RefSeq record per study gene."""
import openpyxl
from regions_long import *
from mellen_data import BASE as MELLEN

KEY=['name','refseq','chrom','start','end','strand']


def geo(pattern):
    f=one(MELLEN,pattern+'*.txt.gz')
    manifest=read(TAB/'mellen_files.tsv')
    assert manifest.loc[manifest.file==f.name,'sha256'].item()==hash_file(f)
    a=read(f).dropna(how='all').rename(columns={'Chr':'chrom','Start':'start','End':'end','Strand':'strand',
                                                'Gene name':'name','Refseq ID':'refseq'})
    assert a.refseq.is_unique and a[KEY].notna().all().all()
    a[['start','end']]=a[['start','end']].astype(int)
    assert a.end.gt(a.start).all()
    return a


def annotation():
    assembled=geo('GSE95599_*genes').rename(columns={' 5mCG/CG':'m_ref',' 5hmCG/CG':'h_ref',' 5mCA/CA':'mca_ref',' 5hmCA/CA':'hmca_ref'})
    for pattern,col,label in [('GSE95583_Nuclear*genes','nuclear RNA-Seq RPKM','rna_ref'),
                      ('GSE95600_*genes','MeCP2 enrichment','binding_ref'),
                      ('GSE95622_*genes','H3K9me3/H3K27ac ratio (HC/EC)','chromatin_ref')]:
        df=geo(pattern)
        assembled=assembled.merge(df[KEY+[col]].rename(columns={col:label}),on=KEY,how='outer',indicator=True,validate='one_to_one')
        assert assembled._merge.eq('both').all()
        assembled=assembled.drop(columns='_merge')
    # Read the published table independently to compare the joint export and two distinct RNA measures.
    f=MELLEN/'pnas.1708044114.sd02.xlsx'
    m=read(TAB/'mellen_supplements.tsv')
    assert hash_file(f)==m.loc[m.file.eq(f.name),'sha256'].item()
    wb=openpyxl.load_workbook(f,data_only=True,read_only=True)
    sheet=wb.active
    header=list(sheet.iter_rows(min_row=2,max_row=2,values_only=True))[0]
    assert header[14:17]==('MeCP2 null Effect size','MeCP2 wt RNA-Seq RPKM','MeCP2 null RNA-Seq RPKM')
    assert not any(header[17:])
    w=pd.DataFrame(sheet.iter_rows(min_row=3,max_col=17,values_only=True),
        columns=KEY+['length','rna_ref','m_ref','h_ref','mca_ref','hmca_ref','binding_ref','chromatin_ref',
                     'MeCP2_effect','MeCP2_wt','MeCP2_null']).dropna(how='all')
    wb.close()
    print('S2',w.shape,'GEO',assembled.shape,flush=True)
    assert w.refseq.is_unique
    z=w.merge(assembled,on=KEY,suffixes=('','_geo'),validate='one_to_one',how='outer',indicator=True)
    print(z._merge.value_counts())
    if not z._merge.eq('both').all():
        print(z.loc[~z._merge.eq('both'),KEY].head(15))
        raise ValueError('Check individual differences in GEO and S2 metadata fields')
    # Some RefSeq records have a supplied length incompatible with their endpoints.
    # Do not let the auxiliary column change the mm10 overlap or select an isoform.
    mismatch=z.length.ne(z.end-z.start)
    print('length conflicts',int(mismatch.sum()))
    write(z.loc[mismatch,KEY+['length']].assign(genomic_bp=(z.end-z.start)[mismatch]),TAB/'mellen_length_conflicts.tsv.gz')
    assert mismatch.sum()==665
    w['consistent_ref']=w.length.eq(w.end-w.start)
    w['length']=w.end-w.start
    assert w.length.gt(0).all()
    errors=[]
    for label in ['m_ref','h_ref','mca_ref','hmca_ref','binding_ref','chromatin_ref','rna_ref']:
        gap=(z[label]-z[label+'_geo']).abs()
        errors.append(dict(label=label,compared=gap.notna().sum(),largest=gap.max(),different=(gap>1.e-7).sum(),
                           nmissing=z[label].isna().sum(),minimum=z[label].min(),maximum=z[label].max()))
    print(pd.DataFrame(errors).to_string(index=False))
    write(pd.DataFrame(errors),TAB/'mellen_compare.tsv')
    # Check the sign of each reported effect against the two supplied mean RPKM columns.
    sign=[]
    d=geo('GSE95583_Dnmt*genes')
    for target,q,e,a,b in [('MeCP2_null',w,'MeCP2_effect','MeCP2_wt','MeCP2_null'),
                 ('Dnmt3a_cKO',d,'Dnmt3a cKO Effect size','Dnmt3a wt RNA-Seq RPKM','Dnmt3a cKO RNA-Seq RPKM')]:
        rows=pd.DataFrame(dict(effect=q[e],difference=q[b]-q[a]))
        print(target,rows.describe().round(4),flush=True)
        for (direction,delta),group in np.sign(rows).groupby(['effect','difference'],dropna=False):
            sign.append(dict(target=target,effect_sign=direction,difference_sign=delta,n=len(group)))
    print(pd.DataFrame(sign).to_string(index=False))
    write(pd.DataFrame(sign),TAB/'mellen_direction.tsv')
    return w


def match(t,r):
    # Chromosome, strand, symbol AND substantial reciprocal genomic overlap are required.
    assert t.gid.is_unique
    ref=r.loc[r.chrom.isin(AUTO)].rename(columns={'start':'start_ref','end':'end_ref','length':'length_ref'})
    y=t[['gid','name',*COLUMNS,'strand','length']].merge(ref,on=['name','chrom','strand'])
    y['common']=np.maximum(0,np.minimum(y.end,y.end_ref)-np.maximum(y.start,y.start_ref))
    y['jaccard']=y.common/(y.length+y.length_ref-y.common)
    y['minimum_overlap']=y.common/np.maximum(y.length,y.length_ref)
    y['sum_ref']=y.m_ref+y.h_ref
    y['frac_ref']=y.h_ref/y.sum_ref
    print('matched no threshold',y.gid.nunique(),'invalid CG sum',y.sum_ref.gt(1.00001).sum(),flush=True)
    ok=y.consistent_ref&y.minimum_overlap.ge(.8)&y.sum_ref.between(.000001,1.000001)&y.m_ref.ge(0)&y.h_ref.ge(0)
    select=y.loc[ok].sort_values(['gid','jaccard','refseq'],ascending=[True,False,True]).drop_duplicates('gid')
    multi=select.refseq.duplicated(keep=False)
    print('one RefSeq selected twice',select.loc[multi,['name','gid','refseq']].to_string(index=False),flush=True)
    select=select.loc[~multi].copy()
    assert select.refseq.is_unique and select.gid.is_unique
    print('matched',len(select), 'minimum Jaccard',select.jaccard.min())
    print(select.groupby('strand').jaccard.quantile([.01,.5,.99]),flush=True)
    write(select,TAB/'mellen_matched.tsv.gz',float_format='%.10g')


if __name__=='__main__':
    data=annotation()
    match(coords(),data)
