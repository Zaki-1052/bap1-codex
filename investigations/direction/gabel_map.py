# investigations/direction/gabel_map.py
"""Lift separate mm9 C/G entries with exact reciprocal sequence checks and strand swaps."""
from strands import *
from gabel_sources import LOCAL
import openpyxl

GEO=TAB/'gabel_inputs.tsv'
MAPPED=KEEP/'gabel'
DESCRIPTIONS=['Cerebellum_'+status+'_dnmt3a_BS-seq_'+i for status in ('WT','cKO') for i in '12']+['Cerebellum_BS-seq','Cortex_BS-seq']
TAGS=['flox1','flox2','deletion1','deletion2','WT_cerebellum','WT_cortex']


def inputs():
    s=read(GEO)
    assert s.title.tolist()==DESCRIPTIONS and s.age.tolist()==['10-11 weeks']*4+['8 weeks']*2
    assert s.genotype.tolist()==['Dnmt3a flx/flx']*2+['Dnmt3a flx/flx Tg(Nes-cre)1Kln/J']*2+['wild type']*2
    assert s.assembly.eq('mm9').all()
    assert s.hash_paper.nunique()==1
    wb_file=LOCAL/Path(s.paper.iloc[0]).name
    assert hash_file(wb_file)==s.hash_paper.iloc[0]
    wb=openpyxl.load_workbook(wb_file,data_only=True,read_only=True)
    sheet=wb['Dnmt3a cKO_Bisulfite-seq_Reads']
    cg=[sheet.cell(i,4).value for i in range(4,8)]
    assert cg==[.701453,.689863,.625684,.631580]
    s['reported']=cg+[np.nan,np.nan]
    s['label']=TAGS
    return s


def maps():
    result={}
    raw=read(RD/'mm9_sites.tsv').set_index('chrom')
    for c in AUTO:
        src=GR/f'{c}_mm9.npy'
        assert hash_file(src)==raw.at[c,'digest']
        p=np.load(src)
        old,ix,rev,size,_,_=coordinates(c,'WGBS')
        assert np.array_equal(p[p.searchsorted(old)],old)
        assert np.all(np.diff(old)>0) and ix.min()>=0 and ix.max()<size
        result[c]=(p,old,ix.astype('i4'),rev,size)
    return result


def extract(r,registry):
    src=LOCAL/r['name']
    assert hash_file(src)==r.sha256
    signature=dict(impl=hash_file(Path(__file__)),original=hash_file(GEO),lift=hash_file(RD/'reciprocal_lift.tsv'),
                   mm9=hash_file(RD/'mm9_sites.tsv'),grid=hash_file(pub.TAB/'grid.tsv'),
                   eight=hash_file(pub.TAB/'cross_assembly.tsv'),common=hash_file(Path(sys.modules['strands'].__file__)))
    dest=MAPPED/(r.gsm+'.npz')
    receipt=MAPPED/(r.gsm+'.json')
    if receipt.exists():
        previous=json.loads(receipt.read_text())
        assert previous['signature']==signature and previous['sha256']==hash_file(dest)
        return previous
    z={c:np.zeros((size,2,2),dtype='u2') for c,(*_,size) in registry.items()}
    qc={c:dict(gsm=r.gsm,label=r.label,chrom=c,reversed=0,autosomal_rows=0,retained_rows=0) for c in AUTO}
    totals=np.zeros(3,dtype='i8')
    previous={c:-1 for c in AUTO}
    seen=set()
    for x in read(src,names=['chrom','base','p','di','context','beta','m','n'],
                  chunksize=800000,dtype=dict(chrom='category',base='category',p='i4',m='i4',n='i4',
                                              di='category',context='category')):
        assert x['di'].eq('CG').all() and x.context.eq('CG').all() and x.base.isin(['C','G']).all()
        assert x.m.min()>=0 and x.n.min()>=1 and x.n.max()<65536 and x.n.ge(x.m).all()
        np.testing.assert_allclose(x.beta,x.m/x.n,atol=1.e-9,rtol=0.)
        totals+=np.array([len(x),x.m.sum(),x.n.sum()])
        for c,q in x.groupby('chrom',observed=True):
            seen.add(c)
            if c not in registry:continue
            p,old,ix,rev,size=registry[c]
            positions=q.p.to_numpy()
            assert np.all(np.diff(positions)>0) and positions[0]>previous[c]
            previous[c]=positions[-1]
            minus=(q.base=='G').to_numpy()
            zero=positions-1-minus
            # All autosomal placements must imply real CpGs at 1-based C/G.
            np.testing.assert_array_equal(p[p.searchsorted(zero)],zero)
            j=old.searchsorted(zero)
            use=(j<len(old))&(old[np.minimum(j,len(old)-1)]==zero)
            i=j[use]
            slot=ix[i]
            strand=(minus[use]^rev[i]).astype('i4')
            assert not z[c][slot,strand,1].any()
            z[c][slot,strand]=q[['m','n']].to_numpy()[use]
            qc[c]['autosomal_rows']+=len(q)
            qc[c]['retained_rows']+=int(use.sum())
            qc[c]['reversed']+=int(rev[i].sum())
    print(r.gsm,'all source data',totals,totals[1]/totals[2],sorted(seen),flush=True)
    assert set(AUTO)<=seen
    if np.isfinite(r.reported):
        assert abs(totals[1]/totals[2]-r.reported)<.00000051
    for c in AUTO:
        m,n=z[c].transpose(2,0,1)
        assert (m<=n).all() and (n>0).sum()==qc[c]['retained_rows']
        qc[c].update(dyads=int((n.max(1)>0).sum()),paired=int((n.min(1)>0).sum()),forward=int((n[:,0]>0).sum()),
                     reverse=int((n[:,1]>0).sum()),modified=int(m.sum()),depth=int(n.sum()),max_depth=int(n.max()))
    np.savez_compressed(dest,**z)
    with np.load(dest) as g:
        for k,s in z.items():np.testing.assert_array_equal(g[k],s)
    notes=dict(signature=signature,gsm=r.gsm,label=r.label,source=r.sha256,sha256=hash_file(dest),bytes=dest.stat().st_size,
               rows=int(totals[0]),m=int(totals[1]),n=int(totals[2]),qc=list(qc.values()))
    tmp=receipt.with_suffix('.partial')
    tmp.write_text(json.dumps(notes,indent=2))
    tmp.replace(receipt)
    return notes


def main():
    MAPPED.mkdir(exist_ok=True)
    t=inputs()
    m=maps()
    rows=[];notes=[]
    for _,r in t.iterrows():
        a=extract(r,m)
        rows.extend(a['qc'])
        notes.append({k:v for k,v in a.items() if k not in ['qc','signature']})
        print(r.gsm,pd.DataFrame(a['qc']).sum(numeric_only=True).to_dict(),flush=True)
    write(pd.DataFrame(rows),TAB/'gabel_support.tsv')
    write(pd.DataFrame(notes),TAB/'gabel_files.tsv')


if __name__=='__main__':main()
