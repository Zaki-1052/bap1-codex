# investigations/cohorts/link_em.py
"""Use two workbook sheets, the FASTQ map and the released QC table to link the nominal deep EM pools."""
from assignment import *
def main():
    key='F0BDTQCUE2V'
    path=DIR/(key+'.xlsx')
    digest='527e9aaeff5af9664e19350278a67d4e8c5236718ee2a54bebfd498e42115373'
    assert hash_file(path)==digest
    w=openpyxl.load_workbook(path,data_only=True,read_only=True)
    print(key,digest,w.sheetnames)
    a=pd.DataFrame(w['260629_R1'].iter_rows(min_row=12,max_row=35,min_col=2,max_col=9,values_only=True),
            columns=['em_label','condition','sex','mouse_type','tag','type','encoded_dob','batch'])
    a['em_row']=np.arange(12,36)
    tagged=[v[0] for v in w['R1_samplescombining'].iter_rows(min_row=22,max_row=45,min_col=3,max_col=3,values_only=True)]
    assert list(a.tag)==tagged
    assert a.tag.is_unique and a.groupby('em_label').size().eq(3).all()
    a['em_sample']=a.condition+'_'+a.sex+a.batch.astype(str)
    assert a.em_label.eq('260629_emseq_'+a.em_sample.str.replace('_','')).all()
    b=read(TAB/'adult_evoC.tsv')
    z=a.merge(b,on=['tag','condition','sex','batch'],validate='one_to_one')
    k=read(TAB/'k36_to_pools.tsv').query("mark=='k36me2'")
    assert len(z)==24
    same=k.merge(a,on='tag',validate='one_to_one')
    z['dob']=z.encoded_dob.map(lambda v:datetime.strptime(str(v),'%y%m%d').date().isoformat())
    ndiff=z.merge(k[['tag','dob']],on='tag',how='inner',suffixes=('_em','_k36')).eval('dob_em!=dob_k36').sum()
    print('different birth dates among 12 K36 mice',ndiff)
    qc=read(R/'investigations/noncg/results/deep_meta.tsv')
    script=P/'emseq-repo/scripts/submit_mch_pipeline.sh'
    print('map',script,hash_file(script))
    z=z.merge(qc[['sample_id','genotype','sex','library']],left_on=['em_sample','condition','sex'],right_on=['sample_id','genotype','sex'],validate='many_to_one')
    assert len(z)==24 and z.library.nunique()==8 and z.em_sample.nunique()==8 and z['sample'].nunique()==8
    for x in z.itertuples():
        assert x.library in script.read_text() and x.em_sample in x.library
    write(z[['tag','dob','condition','sex','batch','sample','em_row','em_sample','library','pilot','both_K36']],TAB/'deep_EM_evoC.tsv')
    print(z.groupby(['sample','em_sample','dob']).size().to_string())
if __name__=='__main__':main()
