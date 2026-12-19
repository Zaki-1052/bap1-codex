# investigations/direction/gabel_pooled.py
"""Complete the sparse series and pool strand counts for GSE60062 only.

The four 10–11-week sources have one line per observed cytosine in
each library. The two 8-week series combine observations from four mice
per tissue. Repeated coordinates are expected, with no mouse identifier.
"""
from gabel_map import *


def grouped(r,registry):
    assert r.series=='GSE60062' and r.age=='8 weeks'
    src=LOCAL/r['name']
    assert hash_file(src)==r.sha256
    dest=MAPPED/(r.gsm+'.npz')
    signature=dict(original=hash_file(GEO),impl=hash_file(Path(__file__)),map=hash_file(HERE/'gabel_map.py'),
            basis=hash_file(HERE/'strands.py'),lift=hash_file(RD/'reciprocal_lift.tsv'),
            mm9=hash_file(RD/'mm9_sites.tsv'),grid=hash_file(pub.TAB/'grid.tsv'),
            eight=hash_file(pub.TAB/'cross_assembly.tsv'))
    receipt=dest.with_suffix('.json')
    if receipt.exists():
        prior=json.loads(receipt.read_text())
        assert prior['signature']==signature and prior['sha256']==hash_file(dest)
        return prior
    z={c:np.zeros((size,2,3),dtype='i4') for c,(*_,size) in registry.items()}
    qc={c:dict(gsm=r.gsm,label=r.label,chrom=c,reversed=0,autosomal_rows=0,retained_rows=0) for c in AUTO}
    totals=np.zeros(3,dtype='i8')
    previous={c:-1 for c in AUTO}
    for x in read(src,names=['chrom','base','p','di','context','beta','m','n'],
                  chunksize=800000,dtype=dict(chrom='category',base='category',p='i4',m='i4',n='i4',
                                              di='category',context='category')):
        assert x['di'].eq('CG').all() and x.context.eq('CG').all() and x.base.isin(['C','G']).all()
        assert x.m.min()>=0 and x.n.min()>=1 and x.n.max()<65536 and x.n.ge(x.m).all()
        np.testing.assert_allclose(x.beta,x.m/x.n,atol=1.e-9,rtol=0.)
        totals+=np.array([len(x),x.m.sum(),x.n.sum()])
        for c,q in x.groupby('chrom',observed=True):
            if c not in registry:continue
            p,old,ix,rev,size=registry[c]
            positions=q.p.to_numpy()
            assert np.all(np.diff(positions)>=0) and positions[0]>=previous[c],(r.gsm,c,positions[0],previous[c])
            previous[c]=positions[-1]
            minus=(q.base=='G').to_numpy()
            zero=positions-1-minus
            np.testing.assert_array_equal(p[p.searchsorted(zero)],zero)
            j=old.searchsorted(zero)
            use=(j<len(old))&(old[np.minimum(j,len(old)-1)]==zero)
            i=j[use]
            slot=ix[i]
            strand=(minus[use]^rev[i]).astype('i4')
            ref=z[c].reshape(-1,3)
            where=2*slot+strand
            for col,values in enumerate([q.m.to_numpy()[use],q.n.to_numpy()[use],1]):
                np.add.at(ref[:,col],where,values)
            qc[c]['autosomal_rows']+=len(q)
            qc[c]['retained_rows']+=int(use.sum())
            qc[c]['reversed']+=int(rev[i].sum())
        print(r.gsm,totals,flush=True)
    sheet=openpyxl.load_workbook(LOCAL/Path(r.paper).name,data_only=True,read_only=True)['Wild-type_Bisulfite-Seq_Reads']
    first=4 if r.label=='WT_cerebellum' else 8
    expected=[sheet.cell(i,5).value for i in range(first,first+4)]
    print(r.gsm,'all source data',totals,totals[1]/totals[2],expected,flush=True)
    assert min(expected)-1.e-6<=totals[1]/totals[2]<=max(expected)+1.e-6
    for c in AUTO:
        m,n,rows=z[c].transpose(2,0,1)
        assert (m<=n).all() and (n>=rows).all() and rows.sum()==qc[c]['retained_rows']
        assert 1<=rows.max()<=4 and n.max()<65536
        qc[c].update(dyads=int((n.max(1)>0).sum()),paired=int((n.min(1)>0).sum()),forward=int((n[:,0]>0).sum()),
                     reverse=int((n[:,1]>0).sum()),modified=int(m.sum()),depth=int(n.sum()),max_depth=int(n.max()),
                     **{'multiplicity_'+str(i):int((rows==i).sum()) for i in range(1,5)})
        z[c]=z[c][:,:,:2].astype('u2')
    np.savez_compressed(dest,**z)
    with np.load(dest) as f:
        for k,s in z.items():np.testing.assert_array_equal(f[k],s)
    notes=dict(signature=signature,gsm=r.gsm,label=r.label,source=r.sha256,sha256=hash_file(dest),bytes=dest.stat().st_size,
               rows=int(totals[0]),m=int(totals[1]),n=int(totals[2]),qc=list(qc.values()))
    tmp=receipt.with_suffix('.partial')
    tmp.write_text(json.dumps(notes,indent=2))
    tmp.replace(receipt)
    return notes


def complete():
    MAPPED.mkdir(exist_ok=True)
    t=inputs()
    m=maps()
    rows=[];notes=[]
    for _,r in t.iterrows():
        a=extract(r,m) if r.series=='GSE67292' else grouped(r,m)
        rows.extend(a['qc'])
        notes.append({k:v for k,v in a.items() if k not in ['qc','signature']})
        print(r.gsm,'reconciled source calls',a['m'],a['n'],'largest depth',max(q['max_depth'] for q in a['qc']),flush=True)
    write(pd.DataFrame(rows),TAB/'gabel_support.tsv')
    write(pd.DataFrame(notes),TAB/'gabel_files.tsv')


if __name__=='__main__':complete()
