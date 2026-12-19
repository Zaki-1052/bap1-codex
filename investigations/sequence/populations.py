# investigations/sequence/populations.py
"""Independent genomic selections and disjoint DNA pools for the sequence tests."""
from grid import *
from trajectory import age_indices
from slopes import matrix,verify,blocks
import pyarrow.parquet as pq
import json

VERSIONS=['primary','lim_free','no_extra','max_strand','geometric','rescue','shifted','site_weights',
          'tet1','tet2','titration1','titration2','depth5','palindrome']
FLAGS=['k4','ring','both','neither','ac_loss','ac']
AGES=['gain','loss']
FOLDS=tiles.FOLDS
EVENTS=['total','M','H','untyped','depth']


def regions():
    file=tiles.TAB/'windows.parquet'
    meta=read(tiles.TAB/'panel_files.tsv').query('file==@file.name')
    assert hash_file(file)==meta.sha256.item()
    labels=[p+str(e)+str(a) for e,a in FOLDS for p in AGES]
    q=pd.read_parquet(file,columns=['chrom','start','n',*labels,*['flag_'+f for f in FLAGS]],use_threads=False)
    assert len(q)==131550 and not q.duplicated(['chrom','start']).any()
    # All coding gene quintiles use the external H3K27ac ranking, before filtering on
    # any response to Bap1. Take points 250 bp inside the gene to require the whole
    # tile. Exclude overlap with another eligible gene body.
    f=R/'investigations/progression/results/switch_genes.tsv.gz'
    g=read(f,usecols=['chrom','start','end','id','d14'])
    assert len(g)==17561 and g.id.is_unique and np.all(np.isfinite(g.d14))
    g['fifth']=pd.qcut(g.d14.rank(method='first'),5,labels=False)+1
    print('normal rankings',hash_file(f),g.groupby('fifth').d14.agg(['size','min','max']).to_dict(),flush=True)
    return q,g


def selections(chrom,q,g):
    fields=['chrom','start','n','wide','clean',*[f'{k}_{t}' for k in tiles.MARKS for t in ['gain','loss','tested']],
            *[f'total{i}' for i in range(16)]] 
    x=tiles.load(chrom,fields,True).query('n>=5 and clean').reset_index(drop=True)
    s=x.start.to_numpy().astype('i8')
    masks={('all','00'):np.ones(len(x),bool)}
    for f in ['ub','ring','ac','atac']:
        y=x[f+'_gain'];z=x[f+'_loss']
        masks[(f+'_gain','00')]=(y&~z).to_numpy()
        masks[(f+'_loss','00')]=(z&~y).to_numpy()
        if f in ['ub','ring']:masks[(f+'_other','00')]=(x[f+'_tested']&~y&~z).to_numpy()
    genes=g[g.chrom==chrom]
    n=np.searchsorted(np.sort(genes.start),s+500)-np.searchsorted(np.sort(genes.end),s,side='right')
    assert np.min(n)>=0
    for lo,name in [(1,'low'),(5,'high')]:
        subset=genes[genes.fifth==lo]
        # Treat the last base conservatively (one base before the tabulated end).
        starts=subset.start.to_numpy()
        ends=subset.end.to_numpy()
        j=ends-starts>=500
        inside=overlaps(s,s+1,starts[j],ends[j]-499)
        masks[('P20_'+name,'00')]=inside&(n==1)
    selected=q[q.chrom==chrom]
    aux=x.start.searchsorted(selected.start)
    np.testing.assert_array_equal(s[aux],selected.start)
    np.testing.assert_array_equal(x.n.values[aux],selected.n)
    for e,a in FOLDS:
        key=str(e)+str(a)
        design,unused=age_indices(e,a)
        z=x[[f'total{i}' for i in design]].to_numpy(float)
        diff=z[:,2:].mean(1)-z[:,:2].mean(1)
        masks[('stable',key)]=(np.abs(diff)<=5)&x.wide.values
        for tag,choice in [('gain',diff>=20),('loss',diff<=-20)]:
            base=choice&x.wide.to_numpy()
            np.testing.assert_array_equal(s[base],selected.loc[selected[tag+key],'start'].values)
            masks[(tag,key)]=base
            for nm in FLAGS:
                group=np.zeros(len(x),bool)
                group[aux]=selected['flag_'+nm].values
                masks[(tag+'_'+nm,key)]=group&base
    return x,masks


def prepare(chrom,frames):
    x,sets=selections(chrom,*frames)
    pos,code,shift,other_cg=get(chrom)
    n=x.n.to_numpy()
    first=pos.searchsorted(x.start)
    assert np.all(pos.searchsorted(x.start+500)-first==n)
    sub=np.repeat(first-np.r_[0,n.cumsum()[:-1]],n)+np.arange(n.sum())
    region=np.repeat(np.arange(len(n)),n)
    assert np.array_equal(pos[sub]//500,x.start.values[region]//500)
    assert np.min(code[sub])>=0 and np.min(shift[sub])>=0
    return x,sets,pos,sub,region,code[sub],shift[sub],other_cg[sub]


def include(group,style,mode):
    if mode=='standard':return style=='primary'
    if mode=='sparse':return group in ['all','gain','loss','P20_low','P20_high','ub_gain','ring_gain']
    if style in ['depth5','shifted','site_weights']:
        return group in ['all','gain','loss','ub_gain','ub_other','P20_high','P20_low','gain_both','loss_ac_loss',
                         'gain_ac_loss','loss_both','stable','ring_gain']
    return group in ['all','gain','loss','gain_both','loss_ac_loss','P20_high','ub_gain']


def groups(x,sets,region,code,shift,y,lab,profile,version,source,spec,writer,base_ok=None,mode='standard',chem=None):
    """One output per unique assay, support, population and assignment.

    y is a dense matrix on all dyads of clean tiles. A site enters on identical
    support across all channels in a given source. A locus with <2 sites supplies
    no within-window comparison and does not enter the level estimate either.
    """
    words,reverse,params,risk=profile
    typ=pref.STYLES.index(version) if version in pref.STYLES else 0
    score=params[typ,shift if version=='shifted' else code,:]
    assert len(score)==len(region)==len(y)
    ok=np.ones(len(code),bool) if base_ok is None else base_ok.copy()
    if version=='lim_free':ok&=~risk[code]
    if version=='no_extra':ok&=score[:,-1]<0
    if version=='depth5':ok&=y[:,4::5].min(1)>=5
    if version=='palindrome':ok&=code==reverse[code]
    if version in ['lim_free','no_extra','depth5','palindrome']:assert not np.all(ok)
    if base_ok is not None or not ok.all():
        counts=np.bincount(region[ok],minlength=len(x))
        ok&=counts[region]>=2
    assert np.all(np.isfinite(y[ok]))
    if lab and version=='primary':
        assert ok.all() and len(region)==x.n.sum()
        n0=x.n.to_numpy()
        starts=np.r_[0,n0.cumsum()[:-1]]
        t=np.add.reduceat(y[:,::5],starts,axis=0)/n0[:,None]
        np.testing.assert_allclose(t,x[[f'total{i}' for i in range(16)]],atol=1.e-5)
    for (group,key),subset in sets.items():
        if not include(group,version,mode):continue
        use=np.flatnonzero(ok&subset[region])
        if len(use)<2:continue
        g=region[use]
        if chem is None:
            z=g;keep=use
        else:
            # For every window compare only sites in the same control chemistry bins.
            # Bins are constructed from the DNA pools absent from this outcome.
            bin_id=chem[key][use]
            groups=g.astype('i8')*1000+bin_id
            order=groups.argsort(kind='stable')
            codes=groups[order]
            _,n=blocks(codes)
            shared=np.repeat(n>=2,n)
            if not shared.any():continue
            z=codes[shared]
            keep=use[order[shared]]
        if len(z)<2:continue
        g0=region[keep]
        if len(keep)==len(y) and chem is None:
            stats=matrix(score,y,z,equal=version!='site_weights')
        else:stats=matrix(score[keep],y[keep],z,equal=version!='site_weights')
        n_tiles=1+np.sum(np.diff(g0)!=0)
        n_cells=1+np.sum(np.diff(z)!=0)
        if version!='site_weights':assert abs(stats[-1,len(score[0])]-n_cells)<1.e-5
        assert n_cells>=n_tiles and len(keep)>=2*n_cells
        val=dict(source=source,version=version,spec=spec,group=group,split=key,tiles=n_tiles,
                 dyads=len(keep),cells=n_cells)
        writer.add(stats,val)


class Save:
    """Compact per-chromosome sufficient statistics, checked on disk after each write."""
    def __init__(self,root,c):
        self.stats=[];self.meta=[];self.root=root;self.chrom=c
    def add(self,a,meta):
        self.stats.append(a)
        self.meta.append(dict(chrom=self.chrom,index=len(self.meta),**meta))
    def complete(self):
        text=pd.DataFrame(self.meta)
        identifiers=['source','version','spec','group','split']
        assert len(text)>0 and not text.duplicated(identifiers).any()
        # Separate sources have different numbers of library outcomes.
        path=self.root/f'{self.chrom}.npz'
        by_source={}
        for label,unit in text.groupby('source',sort=False):
            indices=unit['index'].values
            arr=np.stack([self.stats[j] for j in indices])
            by_source[label]=arr
            text.loc[unit.index,'index']=np.arange(len(indices))
        np.savez_compressed(path,**by_source)
        with np.load(path) as z:
            for name,expected in by_source.items():np.testing.assert_array_equal(z[name],expected)
        text.to_parquet(path.with_suffix('.parquet'),index=False)
        return dict(chrom=self.chrom,n=len(text),bytes=path.stat().st_size,sha256=hash_file(path),
                    index_sha256=hash_file(path.with_suffix('.parquet')))


def laboratory(pos,sub,c):
    all_pos,grid,y,depth=tiles.raw(c)
    np.testing.assert_array_equal(pos,grid)
    n=depth[sub]
    t=100.*y[sub,:,:3]/n[:,:,None]
    y=t[:,:,:2];u=t[:,:,2]-y.sum(2)
    assert u.min()>-1e-10
    return np.stack([t[:,:,2],t[:,:,0],t[:,:,1],u,n],axis=2).reshape(len(sub),-1)


def run_lab(stage):
    dest=KEEP/stage
    dest.mkdir(exist_ok=True)
    csum=[];profile=pref.load()
    frames=regions()
    for chrom in AUTO:
        start=monotonic()
        x,sets,pos,sub,reg,codes,shift,other=prepare(chrom,frames)
        y=laboratory(pos,sub,chrom)
        out=Save(dest,chrom)
        if stage=='lab':
            if chrom in ['chr1','chr19']:
                verify(profile[2][0,codes[:250],:],y[:250,[0,2,4,40,42,60]],reg[:250])
            groups(x,sets,reg,codes,shift,y,True,profile,'primary','lab','all',out)
        elif stage=='sensitivity':
            for key in VERSIONS[1:]:
                groups(x,sets,reg,codes,shift,y,True,profile,key,'lab','all',out,mode='reduced')
        else:raise ValueError(stage)
        csum.append(out.complete())
        print(chrom,csum[-1],round(monotonic()-start,1),flush=True)
        del y
    write(pd.DataFrame(csum),TAB/(stage+'_files.tsv'))


if __name__=='__main__':
    import argparse
    arg=argparse.ArgumentParser()
    arg.add_argument('stage',choices=['lab','sensitivity'])
    run_lab(arg.parse_args().stage)
