# investigations/gene_contacts/code/inputs.py
"""Link the mirrored CpGs, unselected gene bins, and the retained raw 5 kb contacts."""
from pathlib import Path
import hashlib
import os

import numpy as np
import pandas as pd
import h5py

ROOT=Path(__file__).resolve().parents[3]
TARGET=Path(__file__).resolve().parents[1]/'results'
WORK=Path(os.environ.get('WORK',ROOT.parent/'work'))
COOL=Path(os.environ.get('LAB_2','/data2/rs_256'))/'hic/cool'
D=ROOT/'investigations/discordance/results'
M=ROOT/'reviews/synthesis_gene_check/results'
CONT=ROOT/'investigations/contacts'
MAPS=WORK/'retained/contacts/maps'
TEMP=Path(os.environ['TMPDIR'])
AUTOS=[f'chr{i}' for i in range(1,20)]
AGES=['P13','adult']
SAMPLES=[age+f'_ctrl_M{i}' for age in AGES for i in (1,2,3)]
SIZE=5000
TRACK=[]
MIN=4
MAX=100
F=range(8,16)
FIELDS=[f'{c}{j}' for c in 'MHT' for j in range(16)]
RNG=np.random.default_rng(450121)


def note(path):
    path=Path(path)
    with path.open('rb') as handle:
        s=hashlib.file_digest(handle,'sha256').hexdigest()
    for k,where in [('research',ROOT),('work',WORK),('cool',COOL)]:
        if path.is_relative_to(where):
            TRACK.append([k,path.relative_to(where).as_posix(),path.stat().st_size,s])
            return path
    raise ValueError(path)


def read(path):
    path=note(path)
    if path.suffix=='.parquet':
        return pd.read_parquet(path,use_threads=False)
    return pd.read_csv(path,sep='\t')


def save(frame,name):
    out=TARGET/name
    if out.suffix=='.parquet':
        frame.to_parquet(out,index=False,compression='zstd')
    else:
        comp={'method':'gzip','mtime':0} if name.endswith('.gz') else None
        frame.to_csv(out,index=False,sep='\t',na_rep='NA',compression=comp,float_format='%.13g')


def in_mask(intervals,mask):
    lo=np.sort(mask.start)
    hi=np.sort(mask.end)
    return lo.searchsorted(intervals.end,'left')>hi.searchsorted(intervals.start,'right')


def matrices():
    """Verify chromosome order against each source cooler and align the hictk divisors."""
    reference=read(CONT/'results/map_files.tsv')
    bins=read(WORK/'retained/contacts/bins.parquet')[['chrom','start','end','clean']]
    mask=read(D/'mask.tsv.gz')
    bins=bins.copy()
    for c,g in bins.groupby('chrom'):
        ok=~in_mask(g,mask[mask.chrom==c])
        bins.loc[g.index,'clean']=g.clean&ok
    checks=[]
    for s in SAMPLES:
        age,code=s.split('_',1)
        path=COOL/('adult_reps/'+code+'.5000.raw.cool' if age=='adult' else 'P13/reps/'+code+'_merged.5000.cool')
        note(path)
        dig=reference.loc[reference.path.str.endswith('/'+path.name),'sha256']
        assert len(dig)==1 and dig.iloc[0]==TRACK[-1][-1]
        w=np.load(note(MAPS/(s+'_ice.npy')))
        v=read(MAPS/(s+'_coverage.parquet'))
        with h5py.File(path,'r') as h:
            assert h.attrs['bin-size']==SIZE and h.attrs['storage-mode']=='symmetric-upper'
            names=h['chroms/name'].asstr()[:]
            ch=names[h['bins/chrom'][:]]
            ct=h['bins/start'][:]
            take=np.isin(ch,AUTOS)
            assert len(w)==len(ct)
            assert np.array_equal(ct[take],v.start) and np.array_equal(ch[take],v.chrom)
        depth=(v.mid+v.far)
        scale=depth/depth.groupby(v.chrom).transform('median')
        good=np.isfinite(w[take]) & (w[take]>0) & scale.between(.2,4.)
        corr=pd.Series(w[take],index=v.index)[good].corr(scale[good],method='spearman')
        assert corr>.8
        v[s]=np.divide(1,w[take],out=np.zeros(len(v)),where=good)
        bins=bins.merge(v[['chrom','start',s]],on=['chrom','start'],validate='one_to_one',how='left')
        checks.append([s,len(v),good.sum(),corr])
    assert len(bins)==492558 and not bins.isna().any(axis=None)
    bins['valid']=bins.clean&bins[SAMPLES].gt(0).all(axis=1)
    print('all autosomal bins, multi-sample support',len(bins),bins.valid.sum(),flush=True)
    save(pd.DataFrame(checks,columns=['sample','all','eligible','weight_depth_rho']),'maps.tsv')
    return bins


def annotate(x,g,c):
    """Require a complete 5 kb body interval more than 2 kb inside the coding start."""
    x=x.copy().reset_index(drop=True)
    assert np.array_equal(x.start,np.arange(len(x))*SIZE)
    assert not g.index.duplicated().any()
    g=g.sort_values('start')
    assert (g.start.to_numpy()[1:]>=g.end.to_numpy()[:-1]).all()
    lo=g.start.to_numpy()+2001*(g.strand=='+').to_numpy()
    hi=g.end.to_numpy()-2001*(g.strand=='-').to_numpy()
    p=g.start.to_numpy().searchsorted(x.start,'right')-1
    ok=(p>=0)&(x.start.to_numpy()>=lo[p])&(x.end.to_numpy()<=hi[p])&(x.end-x.start==SIZE)
    x['gene']=np.where(ok,g.row_id.to_numpy()[p],-1)
    x['whole']=ok&(x.start>=lo[p]+SIZE)&(x.end<=hi[p]-SIZE)
    x['safe3']=x.valid&x.valid.shift(1,fill_value=False)&x.valid.shift(-1,fill_value=False)
    common=c.groupby(c.pos//SIZE)[FIELDS].mean().astype('f8')
    x=x.join(common)
    n=c.groupby(c.pos//SIZE).size()
    x['n']=n.reindex(x.index,fill_value=0)
    genecheck=c.groupby(c.pos//SIZE).gene.agg(['nunique','first'])
    ix=x.index[ok&(x.n>=10)]
    assert genecheck.loc[ix,'nunique'].eq(1).all() and np.array_equal(genecheck.loc[ix,'first'],x.loc[ix,'gene'])
    x['use']=x.safe3&ok&x.n.ge(10)&(x[[f'M{j}' for j in F]].to_numpy()+x[[f'H{j}' for j in F]].to_numpy()>0).all(axis=1)
    return x


def find_triples(x):
    """A fully genic triple with exactly equal genomic center-to-center distances."""
    keep=[]
    gene=x.gene.to_numpy()
    centers=x.index[x.use].to_numpy()
    use=x.use.to_numpy()
    for j in range(MIN,MAX+1):
        k=centers[(centers>=j)&(centers+j<len(x))]
        k=k[use[k-j]&use[k+j]]
        a=gene[k-j]==gene[k]
        b=gene[k+j]==gene[k]
        z=k[a^b]
        delta=np.where(a[a^b],-j,j)
        keep.append(np.column_stack([z,z+delta,z-delta]))
    t=pd.DataFrame(np.vstack(keep),columns=['center','same','other'])
    assert (gene[t.center]==gene[t.same]).all() and (gene[t.center]!=gene[t.other]).all()
    assert (t.same+t.other==2*t.center).all()
    t['focal']=gene[t.center]
    t['partner']=gene[t.other]
    assert (t.focal>=0).all() and (t.partner>=0).all()
    t['inside15']=x.whole.to_numpy()[t[['center','same','other']]].all(axis=1)
    return t


def peak_sites(x,centers,pairs):
    q=pairs.join(centers.set_index('peak').center.rename('at'),on='peak',validate='many_to_one')
    assert q['at'].notna().all()
    q=q.rename(columns={'same':'pos1','neighbor':'pos2'})
    q['center']=(q['at']//SIZE).astype(int)
    q['same']=q.pos1//SIZE
    q['other']=q.pos2//SIZE
    u=q[['center','same','other']].to_numpy()
    dist=np.abs(u[:,0:1]-u[:,1:])
    take=x.safe3.to_numpy()[u].all(axis=1)&(dist>=MIN).all(axis=1)&(dist<=MAX).all(axis=1)
    assert (np.abs(dist[:,0]-dist[:,1])[take]<=2).all()
    q=q.loc[take].copy()
    return q[q.groupby('peak').peak.transform('size')>=10].reset_index(drop=True)


def aggregate_peak(d,rows,calls):
    # The peak is fixed; both arms have exactly the same count of distance-matched CpGs.
    i=d.set_index('peak')
    p=i.loc[rows.peak.unique(),['focal','other','center','n_anchor']+[f'anchor_{k}' for k in FIELDS]].copy()
    p=p.rename(columns={'other':'partner'})
    p['n_pairs']=rows.groupby('peak').size()
    p['kb']=abs(rows.pos1-rows['at']).groupby(rows.peak).mean()/1000
    for tag,k,g in [('same','pos1','focal'),('other','pos2','partner')]:
        r=calls.set_index('pos').loc[rows[k]].copy()
        assert np.array_equal(r.gene,p.loc[rows.peak,g])
        r['id']=rows.peak.to_numpy()
        m=r.groupby('id')[FIELDS].mean().astype(float)
        p=p.join(m.add_prefix(tag+'_'))
    return p.reset_index()


def process_inputs():
    base=matrices()
    g=read(D/'genes_chemistry.parquet')
    g=g[g.clean_v2&g.isolated]
    coding=read(ROOT/'results/core/genes.tsv.gz')
    g=g.merge(coding[['gene_id','strand']],on='gene_id',validate='one_to_one')
    assert set(g.strand)=={'+','-'}
    src=read(M/'direct_mirror.parquet')
    pairs=read(M/'mirror_pairs.tsv.gz')
    a=read(ROOT/'investigations/acquisition/results/libraries.tsv')
    assert a.condition.to_list()==(['control']*4+['mutant']*4)*2 and a.batch.to_list()==[3]*8+[1,2]*4
    print('genes',len(g),'source mirrors',len(src),'pair count',len(pairs),flush=True)
    summary=[]; grids=[]; mirror=[]; whos=[]
    for chrom in AUTOS:
        c=read(WORK/'retained/discordance/genic'/f'{chrom}.parquet')
        assert c.pos.is_unique and c.pos.is_monotonic_increasing
        x=annotate(base[base.chrom==chrom],g[g.chrom==chrom],c)
        t=find_triples(x)
        rows=peak_sites(x,src,pairs[pairs.chrom==chrom])
        p=aggregate_peak(src,rows,c)
        x[['valid','safe3',*SAMPLES]].to_parquet(TEMP/(chrom+'_weights.parquet'))
        needed=np.unique(t[['center','same','other']].to_numpy())
        save_x=x.loc[needed,['chrom','start','gene','whole','n',*FIELDS]]
        grids.append(save_x)
        whos.append(p.assign(chrom=chrom))
        mirror.append(rows[['peak','pos1','pos2','center','same','other']].assign(chrom=chrom))
        t.to_parquet(TEMP/(chrom+'_triples.parquet'),index=False)
        rows[['peak','center','same','other']].to_parquet(TEMP/(chrom+'_peak.parquet'),index=False)
        print(chrom,'5kb triples',len(t),'focal genes',t.focal.nunique(),'peaks',len(p),'pairs',len(rows),flush=True)
        summary.append([chrom,len(x),x.valid.sum(),x.use.sum(),len(needed),len(t),t.focal.nunique(),len(p),len(rows)])
    save(pd.DataFrame(summary,columns=['chrom','bins','contacts','tested','seen','triples','genes','peaks','mirrors']),'coverage.tsv')
    save(pd.concat(grids),'grid.parquet')
    save(pd.concat(whos),'peaks.parquet')
    save(pd.concat(mirror),'mirrors.parquet')
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'sources.tsv')
    print('Total support',pd.DataFrame(summary).iloc[:,1:].sum().to_list(),flush=True)


if __name__=='__main__':
    process_inputs()
