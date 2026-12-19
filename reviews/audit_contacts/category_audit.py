# reviews/audit_contacts/category_audit.py
"""Verify the current Fig 2C/F percentages, denominators and class sharing on the lab's tested rows."""
from overlap import *
import json,subprocess,re
from collections import Counter
from itertools import combinations

out=Path(sys.argv[1])
print(sys.version,pd.__version__,np.__version__)
raw=pd.read_table(source(loop))
d=pd.read_table(source(loop.parent/'diffhic_3x3_loops_adult_annotated.tsv'))
staged=pd.read_csv(source(f2/'F2A_loop_volcano.csv'))
panelC=pd.read_csv(source(f2/'F2C_anchor_type_composition.csv'),index_col=0)
panelF=pd.read_csv(source(f2/'F2F_loop_fate_by_class.csv'))
for f in ['11_annotate.R','fig2C_anchor_composition.py','fig2F_loop_fate.py']:
    source(loop.parent.parent/'scripts'/f)
figures=f2.parent/'figures'
def pdf(stem):
    file=source(figures/(stem+'.pdf'))
    return subprocess.check_output(['pdftotext','-layout',file,'-'],text=True)
textC=pdf('F2C_anchor_type_composition')
textF=pdf('F2F_loop_fate_by_class')
cells=json.loads(source(f2.parent/'Figure2_plot.ipynb').read_text())['cells']
with (out/'classes_source.txt').open('w') as stream:
    for i in [4,5,10,11]:
        print(f'# Figure2_plot.ipynb, cell {i} (zero-based)',file=stream)
        print(''.join(cells[i]['source']),file=stream)
    print('Rendered PDF labels via pdftotext -layout',textC,textF,sep='\n',file=stream)

assert len(d)==38053 and d.loop_id.is_unique
coord=['chr1','start1','end1','chr2','start2','end2']
assert not d.duplicated(coord).any()
pd.testing.assert_frame_equal(raw,d[raw.columns])
pd.testing.assert_frame_equal(staged,d[staged.columns])
assert d.significant.eq(d.FDR<.05).all()
codes={'invariant':'non_significant','up':'up_in_mutant','down':'down_in_mutant'}
assert np.array_equal(d.direction,np.where(d.FDR>=.05,codes['invariant'],np.where(d.logFC>0,codes['up'],codes['down'])))
positions=pd.concat([d[['chr'+i,'start'+i,'end'+i,'anchor'+i+'_type','direction']].set_axis(cols+['category','direction'],axis=1)
                     for i in ['1','2']],ignore_index=True)
assert positions.groupby(cols).category.nunique().max()==1
print('tested',len(d),'unique anchors',len(keyset(positions)),'instances',len(positions))
print('coordinates shared across how many loop directions',positions.groupby(cols).direction.nunique().value_counts())
C=[];unions={}
for label,code in codes.items():
    sub=positions[positions.direction.eq(code)]
    n=len(sub)//2
    distinct=sub.drop_duplicates(cols)
    print(label,'loops',n,'arm instances',len(sub),'coordinates',len(distinct))
    assert f'{label} (n={n})' in textC
    bins=sub.category.value_counts().reindex(panelC.index,fill_value=0)
    np.testing.assert_allclose(100*bins/len(sub),panelC[label],atol=1e-9)
    printed=[int(v) for v in next(s for s in textC.splitlines() if f'{label} (n={n})' in s).split(')')[-1].split()]
    assert printed==[round(v) for v in panelC[label] if v>=6]
    unions[label]=keyset(distinct)
    for cat,num in bins.items():
        C.append([label,n,len(sub),len(distinct),cat,num,(distinct.category==cat).sum()])
for a,b in combinations(codes,2):print(a,b,'shared coordinates',len(unions[a]&unions[b]))
pd.DataFrame(C,columns=['direction','loops','occurrences','coordinates','class','arm_count','coordinate_count']).to_csv(out/'panelC.tsv',sep='\t',index=False)
x,y=d.anchor1_type,d.anchor2_type
masks=[]
for name in ['Active_Enhancer','enh_pro','Active_Promoter','Polycomb','CTCF']:
    if name=='CTCF':m=d.anchor1_CTCF&d.anchor2_CTCF
    elif name=='enh_pro':m=(x.eq('Active_Enhancer')&y.eq('Active_Promoter'))|(y.eq('Active_Enhancer')&x.eq('Active_Promoter'))
    else:m=x.eq(name)&y.eq(name)
    masks.append(m)
assert (sum(masks[:4])<=1).all()
assert np.array_equal(panelF.n,[int(i) for i in re.findall(r'n=(\d+)',textF)])
printed=Counter(int(i) for i in re.findall(r'(\d+)%',textF))
expected=Counter(round(i) for i in panelF[['pct_gained','pct_lost','pct_invariant']].to_numpy().ravel() if i>=4)
assert printed==expected
F=[]
for m,r in zip(masks,panelF.itertuples(),strict=True):
    assert m.sum()==r.n
    a,b,c=(int((d.direction.eq(codes[g])&m).sum()) for g in ['up','down','invariant'])
    np.testing.assert_allclose(np.array([a,b,c])*100/r.n,[r.pct_gained,r.pct_lost,r.pct_invariant],atol=1.e-8)
    F.append([r.loop_class,r.n,a,b,c,int((m&masks[-1]).sum())])
print('membership count per loop',sum(masks).value_counts().to_dict())
F=pd.DataFrame(F,columns=['class','loops','gained','lost','below_cutoff','both_CTCF'])
print(F)
F.to_csv(out/'panelF.tsv',sep='\t',index=False)
p=d[['loop_id',*coord,'direction','anchor1_type','anchor2_type']].copy()
for name,m in zip(['enh_enh','pro_enh','pro_pro','polycomb_polycomb','both_CTCF'],masks):p[name]=m
p.to_csv(out/'category_membership.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'category_sources.tsv',sep='\t',index=False)
print('PASS')
