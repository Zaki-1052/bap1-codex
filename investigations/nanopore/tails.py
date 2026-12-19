# investigations/nanopore/tails.py
"""Compact reuse of eligible dyads in either reference age tail, including all original lab counts."""
from time import monotonic
from data import np,pd,TMP,TAB,write,read,verify,hash_file,AUTO,ACQ
from design import read_chrom,sites
from regions import SPLITS
from fetch import disk

GROUPS=['gain','loss','gain_both','gain_neither','gain_ac_loss','gain_ac','loss_ac_loss','loss_ac']
GROUPS_KEY=[(label,k) for k in SPLITS for label in GROUPS]
FILE=TMP/'age_sites.npz'


def prepare():
    source=verify(ACQ/'windows.parquet',ACQ/'panel_files.tsv','file')
    flags=pd.read_parquet(source,columns=['chrom','start','n','flag_both','flag_ac_loss','flag_ac','flag_neither'],
                          use_threads=False)
    parts=[]
    for i,c in enumerate(AUTO,1):
        start=monotonic()
        d=read_chrom(c)
        masks=np.stack([d['groups'][name] for name in GROUPS_KEY],axis=1)
        selected=masks.any(axis=1)
        assert np.array_equal(d['start'][selected],flags.loc[flags.chrom.eq(c),'start'].values)
        idx=np.flatnonzero(sites(d,d['minimum']>=5)&selected[d['region']])
        region=d['region'][idx]
        info={key:d[key][idx] for key in ['words','shift','pos','inverted','lab','raw']}
        info.update(chrom=np.full(len(idx),i,dtype='u1'),start=d['start'][region],gc=d['gc'][region],
                    group_matrix=masks[region])
        parts.append(info)
        print(c,selected.sum(),len(idx),round(monotonic()-start,1),flush=True)
        del d
    data={key:np.concatenate([part[key] for part in parts]) for key in parts[0]}
    data['order']=np.array(['_'.join(k) for k in GROUPS_KEY])
    disk(sum(x.nbytes for x in data.values()))
    np.savez_compressed(FILE,**data)
    with np.load(FILE) as h:
        for key,expected in data.items():np.testing.assert_array_equal(h[key],expected)
    write(pd.DataFrame([dict(name=FILE.name,dyads=len(data['chrom']),bytes=FILE.stat().st_size,sha256=hash_file(FILE))]),
          TAB/'age_sites.tsv')
    print(FILE,len(data['chrom']),FILE.stat().st_size)


def get():
    verify(FILE,TAB/'age_sites.tsv')
    with np.load(FILE) as f:
        assert f['order'].tolist()==['_'.join(k) for k in GROUPS_KEY]
        d={k:f[k] for k in f if k!='order'}
    d['region']=d['chrom'].astype('i8')*1_000_000+d['start']//500
    assert np.all(np.diff(d['region'])>=0) and np.all(d['pos']//500==d['start']//500)
    labels=d.pop('group_matrix')
    d['groups']={key:value for key,value in zip(GROUPS_KEY,labels.T)}
    d['mouse']=d['raw'].reshape(len(labels),2,2,2,7).sum(axis=2,dtype='i4')
    assert np.all(d['mouse'][:,:,:,:3].sum(axis=3)>=10)
    return d


if __name__=='__main__':
    prepare()
    d=get()
    for key in SPLITS:
        assert not np.any(d['groups']['gain',key]&d['groups']['loss',key])
        for g in GROUPS:
            group=d['groups'][g,key]
            print(g,key,'sites',group.sum(),'tiles',len(np.unique(d['region'][group])),flush=True)
