# investigations/sequence/published.py
"""Apply the same within-window estimator to published methylomes on shared sites."""
from populations import *
from cross_assembly import RD,GR,matches
import independent

TET=R/'investigations/tet_reference/results'
PCK=W/'retained/tet_reference/full'
PC_IDS=['SRR13665299','SRR13665300','SRR13665291','SRR13665297','SRR13665292','SRR13665298']
GU=[f'GSM{i}' for i in range(5683981,5683989)]
LI=[f'GSM{i}' for i in [*range(6346236,6346240),*range(5050891,5050899)]]


def validate():
    t=read(R/'investigations/valleys/results/li_all_sources.tsv')
    assert list(t.gsm)==LI
    assert list(t['sample'])==['MethylC-seq_'+tag+'_rep'+str(i+1) for tag,n in
                              [('P39_Control',2),('P39_Dnmt3a_cKO',2),('P0_Control',6),('P0_Dnmt3a_cKO',2)] for i in range(n)]
    for r in t.itertuples():
        assert hash_file(GR/'li'/f'{r.gsm}.npz')==r.sha256
    g=read(RD/'gu_checks.tsv')
    assert list(g.gsm[:8])==GU and g.assembly[:8].eq('mm9').all()
    assert list(g.title[:8])==[k+'_Neuron nuclei_Me_'+i for k in ['WT','3a1KO','3a2KO','3a1dN'] for i in '12']
    p=read(TET/'ncbi_runs.tsv').set_index('run').loc[PC_IDS]
    expected=['Pcp2-Cre::Tet1-/-/Tet2-/-/Tet3-/- rep1','WT rep1','WT rep2']
    for idx,title in enumerate(p.experiment_title):
        contrast='OxBS-Seq' if idx%2==0 else 'BS-Seq'
        assert 'Purkinje cell p56 '+contrast+' '+expected[idx//2] in title
    return independent.control_meta()


def rates(v):
    m,n=v[:,:,0],v[:,:,1]
    assert n.min()>=0 and m.min()>=0 and np.all(n>=m)
    return np.divide(100.*m,n,out=np.full(m.shape,np.nan),where=n>0),n


def he(chrom,meta,idx):
    samples=[]
    for name in meta.gsm:
        with np.load(independent.GRID/f'{name}.npz') as f:samples.append(f[chrom][idx])
    d=np.stack(samples,axis=1).reshape(len(idx),4,3,2)
    # One WGBS and two technical TAB measurements from each of four mice.
    z=np.stack([d[:,:,0],d[:,:,1:].sum(2,dtype='i4')],axis=2).reshape(len(idx),8,2)
    assert np.array_equal(d.sum(axis=(0,1,2)),z.sum(axis=(0,1)))
    return rates(z)


def gu(chrom,grid,idx):
    f=GR/'gu'/(chrom+'.npz')
    original=read(RD/'gu_joint.tsv').query('chrom==@chrom')
    assert hash_file(f)==original.sha256.dropna().item()
    with np.load(f) as z:
        assert z['samples'].tolist()==GU
        np.testing.assert_array_equal(grid,z['pos'])
        r=z['values']
        assert r.min()>=-1 and r.max()<=1000
    ok=np.all(r>=0,axis=1)
    assert ok.sum()==original.complete.iloc[0]
    values=r[idx].astype(float)/10.
    values[values<0]=np.nan
    return values,ok[idx]


def li(chrom,idx):
    d=[]
    for label in LI:
        with np.load(GR/'li'/(label+'.npz')) as z:d.append(z[chrom][idx])
    return rates(np.stack(d,axis=1))


def pc(chrom,idx,info,rule):
    data=[]
    for run in PC_IDS:
        file=PCK/run/(chrom+'.npz')
        counts=read(TET/f'{run}_counts.tsv').query('chrom==@chrom').set_index('mode')
        with np.load(file) as z:
            if rule=='r1_or_r2':modes=['r1','r2']
            else:modes=[rule]
            for j,mode in enumerate(modes):
                raw=z[mode]
                assert raw.shape[1]==2 and raw.sum()==counts.at[mode,'events']
                assert raw[:,1].sum()==counts.at[mode,'n_C']
                if j==0:top=raw
                else:
                    use=~top.any(axis=1)
                    top[use]=raw[use]
        if rule=='r1_or_r2':info.append(dict(chrom=chrom,run=run,bytes=file.stat().st_size,sha256=hash_file(file)))
        agg=top.reshape(-1,2,2)[idx].sum(axis=1,dtype='i4')
        data.append(np.column_stack([agg[:,1],agg.sum(1)]))
    return rates(np.stack(data,axis=1))


def collect(stage,chrom,meta,inputs,profile,frames):
    x,sets,pos,sub,region,codes,shift,other=prepare(chrom,frames)
    with np.load(C/(chrom+'.npz')) as source:uk=source['pos']
    r=uk.searchsorted(pos[sub])
    np.testing.assert_array_equal(uk[r],pos[sub])
    target=np.fromfile(GR/f'{chrom}_target.bin',dtype='<i4')
    ix=target.searchsorted(pos[sub])
    np.testing.assert_array_equal(target[ix],pos[sub])
    good=matches(chrom)[sub]
    records=Save(KEEP/stage,chrom)
    def summarize(src,y,ok,tag,mode='standard',variant=False):
        assert y.shape[0]==len(region) and np.all(np.isfinite(y[ok]))
        for style in (['primary','shifted','rescue'] if variant else ['primary']):
            groups(x,sets,region,codes,shift,y,False,profile,style,src,tag,records,
                   base_ok=ok,mode=mode if style=='primary' else 'sparse')
        print(chrom,src,tag,len(region),int(ok.sum()),flush=True)
    z,n=he(chrom,meta,ix)
    summarize('he',np.column_stack([z,n]),good&(n.min(1)>=3),'d3',variant=True)
    summarize('he',np.column_stack([z,n]),good&(n.min(1)>=5),'d5','sparse')
    gv,ok=gu(chrom,target,ix)
    summarize('gu',gv,good&ok,'observed',variant=True)
    y,m=li(chrom,r)
    late=m[:,:4].min(1)>=5
    young=m[:,4:].min(1)>=2
    summarize('li',y,late&young,'both',variant=True)
    summarize('li39',y[:,:4],late,'adult','sparse')
    summarize('dnmt',np.column_stack([gv,y]),good&ok&late&young,'common','sparse')
    # Cross-fit a positive control for strong Dnmt3a dependence. Screen one
    # independently indexed control and one cKO, test using the remaining two.
    for wt in (0,1):
        for ko in (2,3):
            eligible=late
            n=np.bincount(region[eligible],minlength=len(x))
            d=np.bincount(region[eligible],weights=y[eligible,ko]-y[eligible,wt],minlength=len(x))
            e=(n>=5)&(d<=-20*n)
            j=(n>=5)&(np.abs(d)<=5*n)
            use=y[:,[1-wt,5-ko]]
            for name,val in [('strong',e),('stable',j)]:
                key={'strong':'drop','stable':'nearzero'}[name]+str(wt)+str(ko)
                summarize('dnmt_held',use,eligible&val[region],key,'sparse')
    for rule in ['r1_or_r2','r1_single','r1']:
        p,h=pc(chrom,r,inputs,rule)
        base=np.column_stack([p,h])
        ok=np.all(h>=1,axis=1)
        summarize('pc6',base,ok,rule,'sparse',variant=rule=='r1_or_r2')
        if rule=='r1_or_r2':
            for label,ix in [('wt1',[0,1,2,3]),('wt2',[0,1,4,5])]:
                t=p[:,ix]
                summarize('pc4',t,np.all(h[:,ix]>=1,axis=1),label,'sparse')
    return records.complete()


def run():
    stage='published'
    (KEEP/stage).mkdir(exist_ok=True)
    frames=regions()
    profile=pref.load()
    meta=validate()
    info=[];stamps=[]
    for chrom in AUTO:
        t=monotonic()
        rec=collect(stage,chrom,meta,info,profile,frames)
        print('done',chrom,rec,round(monotonic()-t,2),flush=True)
        stamps.append(rec)
    write(pd.DataFrame(info),TAB/'purkinje_sources.tsv')
    write(pd.DataFrame(stamps),TAB/(stage+'_files.tsv'))


if __name__=='__main__':run()
