# reviews/merged_genes/check.py
"""Cross-check the supplemental-figure unit using bioframe and the raw RefSeq coding fields."""
import bioframe
from common import *
source=read(R/'investigations/polycomb/results/h3k27me1_sources.tsv').set_index('label')
for label in ['dpa_v2','curated','unpublished']:
    assert hash_file(source.loc[label,'path'])==source.loc[label,'sha']
paper=Path(source.loc['unpublished','path']).read_text()
assert '20519 protein coding genes' in paper
bed12=read(source.loc['curated','path'],header=None,usecols=range(8),names=COLUMNS+['name','score','strand','cds_start','cds_end'])
bed12['coding']=bed12.cds_start<bed12.cds_end
assert ((~bed12.coding)==bed12.name.str.startswith('NR_')).all()
a=bioframe.cluster(bed12,min_dist=None)
print('bioframe',bioframe.__version__,'transcripts',len(a),a.columns)
u=a.groupby(['chrom','cluster']).agg(start=('start','min'),end=('end','max'),coding=('coding','sum'),n=('name','size'),
                                   strands=('strand','nunique')).reset_index()
t=read(source.loc['dpa_v2','path']).rename(columns={'seqnames':'chrom'})
z=t.merge(u,on=COLUMNS,how='left',validate='one_to_one')
assert z.n.notna().all() and len(z)==20526
assert (np.sign((z.Conc_mut-z.Conc_ctrl)[z.FDR<.05])==np.sign(z.Fold[z.FDR<.05])).all()
d=z[~z.chrom.eq('chrM')].copy()
d['state']=np.where(d.FDR>=.05,'other',np.where(d.Fold>0,'gain','loss'))
totals=[]
for name,b in [('non_mito',d),('no_CDS',d[d.coding==0]),('two_strands',d[d.strands==2]),('multiple',d[d.n>1])]:
    totals.append(dict(group=name,n=len(b),**b.state.value_counts().to_dict()))
out=pd.DataFrame(totals)
print(out)
assert out.iloc[0][['n','gain','loss']].to_list()==[20519,458,344]
assert out.iloc[1][['n','gain','loss']].to_list()==[2519,4,37]
write(out,Path(__file__).parent/'checked.tsv')
