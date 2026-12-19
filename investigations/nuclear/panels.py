# investigations/nuclear/panels.py
"""Recover the reference loci and perturbation measurements without using Bap1 molecular outcomes."""
from sources import *
from regions import clean
import bioframe as bf

# The lab reorganized the shared tree after the original analysis. Keep
# the original 171 regions pinned even when the project is relocated.
LABDOMAIN=Path(os.environ.get('MEGAENHANCER_RESULTS',L/'hic/cool/exploratory/megaenhancer_report/results'))
EXPECTED_MEGA='1873006e84619973b75b618b5e0b9706a977a1fc22cdbf1c05215c8a33272b31'
INPUTS={}
def file(name):
    p=one(PUB,name)
    digest=hash_file(p)
    listing=pd.concat([read(TAB/'nature_files.tsv'),read(TAB/'supplements_files.tsv')])
    assert listing.loc[listing.name.eq(p.name),'sha256'].item()==digest
    INPUTS[str(p)]=digest
    return p

def merged(df):
    return bf.merge(df[COLUMNS],min_dist=0)
def check_coords(q):
    q=q.copy()
    for key in ['start','end']:
        assert (q[key].astype(int)==q[key]).all()
        q[key]=q[key].astype('int64')
    assert q.chrom.isin(AUTO+['chrX','chrY']).all() and (q.start>=0).all()
    assert (q.end<=q.chrom.map(LENGTHS)).all() and (q.end>q.start).all()
    q['width']=q.end-q.start
    q['center']=(q.start+q.end)//2
    q['autosomal']=q.chrom.isin(AUTO)
    return clean(q)

def links(w,ref):
    name,size,n=('Fig. 4e',105000,195) if ref=='enh' else ('Extended Data Fig. 7e',100000,261)
    src=w[name]
    assert src.iloc[2,[4,5,14,15,16,17,18]].tolist()==['P6','P22','d2','d4','d8','d14','d28']
    t=src.iloc[3:].copy()
    assert (t.iloc[:,[1,2,3]].values==t.iloc[:,[11,12,13]].values).all()
    data=t.iloc[:,[1,2,3,4,5,14,15,16,17,18]].copy()
    data.columns=COLUMNS+['P6','P22','d2','d4','d8','d14','d28']
    data['source_row']=data.index+1
    data['locus']=[ref+str(i+1).zfill(3) for i in range(len(data))]
    for key in ['P6','P22','d2','d4','d8','d14','d28']:
        data[key]=data[key].astype(float)
        print(ref,key,int(np.isfinite(data[key]).sum()),'median',round(data[key].median(),3))
    out=check_coords(data.reset_index(drop=True))
    assert (out.width==size).all() and len(out)==n and not out.duplicated(COLUMNS).any()
    assert (out.start%5000==0).all()
    return out

def etv_groups(enh,five):
    assert five.iloc[2,[0,4,8]].tolist()==['Etv1KD DN (str)','Etv1KD DN (weak)','NC']
    sets=[]
    for group,j,n in [('strong',0,41),('weak',4,104),('NC',8,50)]:
        assert five.iloc[3,j:j+4].tolist()==['d8 ctrl','d8 KD','d14 ctrl','d14 KD']
        d=five.iloc[4:,j:j+4].dropna(how='all').astype(float)
        assert len(d)==n and np.isfinite(d).all().all()
        d.columns=['d8_ctrl5j','d8_KD','d14_ctrl5j','d14_KD']
        d['row5j']=d.index+1
        d['group']=group
        d['d14_log2KD']=np.log2(d.d14_KD/d.d14_ctrl5j)
        d['d8_log2KD']=np.log2(d.d8_KD/d.d8_ctrl5j)
        sets.append(d)
    k=pd.concat(sets,ignore_index=True)
    assert len(k)==len(enh)
    # The two sheets list d8 control scores printed at different precisions. No row-order assumption.
    distance=np.abs(enh.d8.to_numpy()[:,None]-k.d8_ctrl5j.to_numpy()[None,:])
    nearest=distance.argmin(axis=1)
    match=distance.min(axis=1)
    second=np.partition(distance,1,axis=1)[:,1]
    assert np.all(match<5.1e-10) and np.all(second>1.e-7) and len(np.unique(nearest))==len(enh)
    print('maximum d8 error',match.max(),'minimum other distance',second.min())
    v=pd.concat([enh,k.iloc[nearest].reset_index(drop=True)],axis=1)
    v['d8_error']=match
    v['alternative_gap']=second
    v['d14_difference']=v.d14_ctrl5j-v.d14
    assert np.array_equal(v.group,np.select([v.d14_log2KD<-.2,v.d14_log2KD<-.05],['strong','weak'],default='NC'))
    print('day 14 correlations and score ranges')
    for g,a in v.groupby('group'):
        print(g,len(a),a.d14.corr(a.d14_ctrl5j),a.d14_log2KD.min(),a.d14_log2KD.max())
    return v

def enhancers(w,mode):
    if mode=='ac':
        z=w['Fig. 4f']
        assert z.iloc[2,4:8].tolist()==['d4','d8','d14','d28']
        q=z.iloc[3:,1:8].copy()
        q.columns=COLUMNS+['d4','d8','d14','d28']
        assert len(q)==191
    elif mode=='etv':
        z=w['Extended Data Fig. 9c']
        assert z.iloc[2,3:].tolist()==['logFC','logCPM','LR','PValue','FDR','wt1','wt2','wt3','KD1','KD2','KD3']
        q=z.iloc[3:].copy()
        q.columns=COLUMNS+z.iloc[2,3:].to_list()
        for col in q.columns[3:]:q[col]=q[col].astype(float)
        q['computed']=q[['KD1','KD2','KD3']].mean(axis=1)-q[['wt1','wt2','wt3']].mean(axis=1)
        assert q.FDR.lt(.05).all() and (q.computed*q.logFC>0).all()
        q['direction']=np.where(q.logFC>0,'gain','loss')
        assert len(q)==1067
    else:raise ValueError(mode)
    q['source_row']=q.index+1
    q['locus']=[mode+str(i+1).zfill(4) for i in range(len(q))]
    assert q.notna().all().all()
    return check_coords(q.reset_index(drop=True))

def transcripts(w):
    s=w['Supplementary Table 3']
    groups=[]
    for name,start,ctrl,ko,n in [('top1_2b',0,6,6,244),('etv1',20,6,6,1662),('brd4',40,7,11,656)]:
        assert s.iloc[1,start:start+7].tolist()==['transcript ID','Symbol','logFC','logCPM','LR','PValue','FDR']
        c=[f'ctrl{i+1}' for i in range(ctrl)]
        e=[f'perturbed{i+1}' for i in range(ko)]
        assert s.iloc[1,start+7:start+7+ctrl].tolist()==c
        x=s.iloc[2:,start:start+7+ctrl+ko].copy()
        x.columns=['tx','name','logFC','logCPM','LR','PValue','FDR']+c+e
        x=x[x.tx.notna()].copy()
        assert x.tx.is_unique and len(x)==n
        x['source_row']=x.index+1
        for key in ['logFC','logCPM','LR','PValue','FDR']+c+e:x[key]=x[key].astype(float)
        x['control_obs']=x[c].mean(axis=1)
        x['treated_obs']=x[e].mean(axis=1)
        x['computed']=x.treated_obs-x.control_obs
        assert (x.computed*x.logFC>0).all() and x.FDR.lt(.01).all()
        x['perturbation']=name
        x['type']='syncTRAP' if name=='brd4' else 'FANS'
        x['over_threshold']=x.logFC.abs()>.585
        x['direction']=np.where(x.logFC<0,'loss','gain')
        print(name,len(x),x.name.nunique(),'directional conflict',int(x.groupby('name').direction.nunique().gt(1).sum()))
        groups.append(x)
    return pd.concat(groups,ignore_index=True)
def long_tx(w4,w5,tx):
    frames=[]
    for key,source,skip,n,cols in [
        ('brd4_loss',w4['Fig. 6c'],4,165,COLUMNS+['tx','name','ctrl8','kd8','ctrl14','kd14']),
        ('etv1_loss',w5['Extended Data Fig. 9f'],4,105,COLUMNS+['strand','tx','name','ctrl8','ctrl8_gd','kd8','kd8_gd','ctrl14','ctrl14_gd','kd14','kd14_gd']),
        ('etv1_gain',w5['Extended Data Fig. 9g'],3,334,COLUMNS+['strand','tx','name','ctrl14','kd14'])]:
        d=source.iloc[skip:,:len(cols)].copy()
        d.columns=cols
        d['source_row']=d.index+1
        assert len(d)==n and d.tx.notna().all()
        q=check_coords(d)
        mark,sign=key.split('_')
        f=tx.query('perturbation==@mark')
        y=q.merge(f[['tx','name','logFC','direction','over_threshold']],on=['tx','name'],how='left',validate='many_to_one')
        y['group']=key
        print(key,'rows',len(d),'unique tx',q.tx.nunique(),'genes',q.name.nunique(),'unmatched',y.logFC.isna().sum(),
              'opposite',int(y.direction.dropna().ne(sign).sum()),'short',q.width.le(100000).sum(),
              'weak',y.over_threshold.eq(False).sum(),'chrX',sum(q.chrom=='chrX'))
        frames.append(y)
    return pd.concat(frames,ignore_index=True)
def inventory(panels):
    out=[]
    for name,q in panels.items():
        q=q[q.autosomal]
        m=merged(q)
        z=dict(panel=name,n=len(q),passing=int(q.clean.sum()),span=int(q.width.sum()),mean_width=q.width.mean(),
               over100kb=int(q.width.gt(100000).sum()),n_merged=len(m),unique_bp=int((m.end-m.start).sum()))
        for alt,b in panels.items():
            z['hits_'+alt]=int(overlap_mask(q,b).sum())
            y=bf.overlap(m,merged(b[b.autosomal]),how='inner',return_overlap=True)
            z['bp_'+alt]=int((y.overlap_end-y.overlap_start).sum())
        assert z['bp_'+name]==z['unique_bp']
        out.append(z)
    print(pd.DataFrame(out).to_string(index=False),flush=True)
    return pd.DataFrame(out)
def main():
    w=[pd.read_excel(file(f'41556*MOESM{j}*.xlsx'),header=None,sheet_name=None,keep_default_na=False,na_values=['']) for j in [3,4,5]]
    h=links(w[1],'enh')
    g=links(w[2],'gene')
    e=etv_groups(h,w[1]['Fig. 5j'])
    ac=enhancers(w[1],'ac')
    kd=enhancers(w[2],'etv')
    tx=transcripts(w[0])
    lt=long_tx(w[1],w[2],tx)
    write(tx,TAB/'perturbed_transcripts.tsv.gz')
    write(lt,TAB/'long_transcripts.tsv.gz')
    s=pd.read_excel(file('biolopen*TableS1*xlsx'))
    s.columns=COLUMNS+['hgd']
    s=check_coords(s)
    bedfile=LABDOMAIN/'enh_domains_mega.bed'
    INPUTS[str(bedfile)]=hash_file(bedfile)
    assert INPUTS[str(bedfile)]==EXPECTED_MEGA
    lab=check_coords(read(bedfile,header=None,names=COLUMNS+['locus']))
    assert len(lab)==171
    panels={'enh':e,'gene':g,'ac':ac,'etv_ac':kd,'hgd':s,'lab':lab}
    for name,q in panels.items():
        write(q,TAB/f'{name}_loci.tsv.gz')
        write(merged(q[q.autosomal&q.clean]),TAB/f'{name}_merged.tsv')
    write(inventory(panels),TAB/'panel_overlap.tsv')
    write(pd.DataFrame(INPUTS.items(),columns=['path','sha256']),TAB/'panel_inputs.tsv')
    for name in e.group.unique():
        q=e[e.group.eq(name)]
        hits=overlap_mask(q,kd[kd.direction.eq('loss')])
        print('ED9c negative overlaps',name,hits.sum(),len(hits),'any hit',overlap_mask(q,kd).sum())
    print('9c loss/gain by inclusion')
    print(kd.groupby(['autosomal','clean','direction']).size().to_string())
if __name__=='__main__':main()

