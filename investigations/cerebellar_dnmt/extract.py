# investigations/cerebellar_dnmt/extract.py
"""Recover age and chromatin screens, exact 8-mers, sparse Gabel rows and normal references."""
from study import *
import json
import platform
import scipy
import pyarrow as pa
pa.set_cpu_count(1)
sys.path.insert(0,str(DIRECTION))
from panel import pop, matches, pref, strand_profiles, LAB, REGISTRY, pub, ORDER

def inputs():
    assert ORDER==SCREENS
    g=read(UP/'gabel_files.tsv')
    md=read(UP/'gabel_inputs.tsv')
    assert g.gsm.tolist()==md.gsm.tolist()
    assert g.label.tolist()[:5]==LIBS
    assert md.gsm.tolist()[:5]==['GSM'+str(i) for i in [1643930,1643931,1643932,1643933,1464464]]
    assert md.series.tolist()[:5]==['GSE67292']*4+['GSE60062']
    assert md.age.tolist()[:5]==['10-11 weeks']*4+['8 weeks']
    assert g.source.tolist()==md.sha256.tolist()
    he=read(UP/'files_WGBS.tsv').iloc[:2]
    meta=read(REGISTRY/'TAB_files.tsv').query("week==7 and assay=='WGBS'")
    assert he['sample'].tolist()==meta.gsm.tolist()==['GSM4154655','GSM4154659']
    assert he.source.tolist()==meta.sha256.tolist()
    paths=[]
    for name,subfolder,digest in [(v.gsm,'gabel',v.sha256) for v in g.iloc[:5].itertuples()]+[
            (v.sample,'',v.sha256) for v in he.itertuples()]:
        file=FROZEN/subfolder/(name+'.npz')
        assert hash_file(file)==digest
        paths.append(file)
    files=[UP/('gabel_'+key+'.tsv') for key in ['support','files','inputs']]+[
           UP/'files_WGBS.tsv',REGISTRY/'TAB_files.tsv',LAB,REGISTRY/'tiles.tsv',pub.TAB/'grid.tsv',
           pub.TAB/'profile_hash.tsv',pub.TAB/'cross_assembly.tsv',DIRECTION/'panel.py',
           Path(pop.__file__),Path(pref.__file__),R/'investigations/acquisition/trajectory.py',
           R/'investigations/acquisition/tiles.py',*paths]
    write(pd.DataFrame([dict(path=str(f.relative_to(R.parent)) if f.is_relative_to(R.parent) else str(f),
        sha256=hash_file(f)) for f in files]),OUT/'inputs.tsv')
    return paths


def scores():
    words,comp,_,_=pref.load()
    delta=strand_profiles(np.arange(len(words)))
    assert len(words)==4096 and np.array_equal(words[comp],[pref.rc(w) for w in words])
    a=pd.DataFrame(delta[:,[0,1,2,6]],columns=COEFS[1:5])
    a=a.assign(word=words,comp=comp,code=np.arange(len(a)))
    write(a,OUT/'scores.tsv.gz')
    print('score input',read(pub.TAB/'profile_hash.tsv').to_dict('records'))


def get_counts(c,paths,match):
    g=[]
    q=read(UP/'gabel_support.tsv').query('chrom==@c').set_index('label')
    for i,path in enumerate(paths):
        with np.load(path) as f:
            z=f[c]
        assert z.shape==(len(match),2,2) and not z[~match].any()
        m,n=z.transpose(2,0,1)
        assert (n>=m).all()
        if i<5:
            row=q.loc[LIBS[i]]
            assert n.sum()==row.depth and m.sum()==row.modified
            assert (n.min(axis=1)>0).sum()==row.paired
            assert (n.max(axis=1)>0).sum()==row.dyads
        g.append(z)
    return np.stack(g[:5],axis=1),np.stack(g[5:],axis=1)


def tags_and_coverage(x,masks,region,exact):
    codes=np.zeros((len(x),4),dtype='u1')
    cov=[]
    for k,key in enumerate(SCREENS):
        for j,group in enumerate(GROUPS):
            age=group.split('_')[0]
            if group.endswith('_KR'):
                flag=masks[age+'_both',key]&~masks[age+'_ac_loss',key]
            elif group.endswith('_Aclow'):
                flag=masks[age+'_ac_loss',key]&~masks[age+'_both',key]
            elif group=='gain_neither_noac':
                flag=masks['gain_neither',key]&~masks['gain_ac_loss',key]
            else:
                flag=masks[group,key if group!='all' else '00']
            assert not (codes[flag,k] & (1<<j)).any()
            codes[flag,k]|=1<<j
            sel=flag[region]
            cov.append(dict(screen=key,group=group,windows=int(flag.sum()),
                            grid=int(sel.sum()),exact=int((sel&exact).sum())))
    return codes[region],cov


def main():
    print(sys.version,platform.platform())
    print('numpy',np.__version__,'pandas',pd.__version__,'scipy',scipy.__version__,'pyarrow',pa.__version__)
    paths=inputs()
    scores()
    frames=pop.regions()
    files=[];coverage=[]
    for c in AUTO:
        x,masks,pos,sub,reg,word,near,_=pop.prepare(c,frames)
        exact=matches(c)
        g,he=get_counts(c,paths,exact)
        codes,cov=tags_and_coverage(x,masks,reg,exact[sub])
        coverage.extend(dict(chrom=c,**row) for row in cov)
        # Only paired WT benchmark rows or sites touched by a sparse library are needed later.
        used=(g[:,:4,:,1].max((1,2))>0)|(g[:,4,:,1].min(1)>0)
        idx=used[sub]
        assert exact[sub[idx]].all()
        result=dict(pos=pos[sub[idx]],tags=codes[idx],code=word[idx],near=near[idx],
                    g=g[sub[idx]],he=he[sub[idx]])
        dst=SCRATCH/(c+'.npz')
        np.savez_compressed(dst,**result)
        with np.load(dst) as f:
            for key,val in result.items():np.testing.assert_array_equal(f[key],val)
        files.append(dict(chrom=c,rows=int(idx.sum()),bytes=dst.stat().st_size,sha256=hash_file(dst)))
        print(c,files[-1])
    support=pd.DataFrame(coverage).groupby(['group','screen'],sort=False,as_index=False)[['windows','grid','exact']].sum()
    assert support.query("group=='gain' and screen=='11'").windows.item()==83834
    write(support,OUT/'eligible.tsv')
    write(pd.DataFrame(files),OUT/'derived.tsv')
    print(support.to_string(index=False))


if __name__=='__main__':main()
