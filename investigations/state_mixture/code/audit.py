# investigations/state_mixture/code/audit.py
"""Check physical coordinates, map peak orders, verify source identities and annotate visibility."""
from common import *
import pysam


def nearest(candidates, lookup):
    """Nearest reference center with the original lower-coordinate tie rule."""
    idx = np.empty(len(candidates),int)
    for chr_,ii in candidates.groupby('chrom').indices.items():
        loc = lookup[lookup.chrom==chr_].sort_values('center')
        pos = candidates.center.to_numpy()[ii]
        p = loc.center.to_numpy()
        j = p.searchsorted(pos)
        a = np.maximum(j-1,0)
        b = np.minimum(j,len(p)-1)
        idx[ii] = loc.index.to_numpy()[np.where(np.abs(p[a]-pos)<=np.abs(p[b]-pos),a,b)]
    result = lookup.loc[idx]
    assert np.array_equal(candidates.chrom,result.chrom)
    distance = np.abs(candidates.center.to_numpy()-result.center.to_numpy())
    return idx,distance


def elements(w, r, seq):
    x = readtab(LINEAGE/'cre_coordinates.tsv.gz',usecols=['order','peak','chrom','start','end','center',
                 'clean','external_ctcf','cgi','primary','annotation','ref_type','tss_distance'])
    assert set(x.chrom.unique())==set(AUTO) and x.order.is_unique and len(x)==258052
    assert (x.start+501==x.end).all() and (x.start+250==x.center).all()
    assert (x.groupby('chrom').center.diff().dropna()>=501).all()
    keys = readtab(W/'downloads/lineage/Mouse_Cereb_ATAC_CRE_info.txt',usecols=['peak'])
    np.testing.assert_array_equal(keys.peak.iloc[x.order],x.peak)
    for y in [w,r]:
        idx,d = nearest(y, x[x.clean])
        np.testing.assert_array_equal(x.order.iloc[idx], y.cre_order)
        np.testing.assert_array_equal(d,y.cre_distance)
        assert (x.loc[idx,'clean']).all()
    sources = pd.concat([w[['chrom','center']],r[['chrom','center']]]).drop_duplicates().reset_index(drop=True)
    x['nearest_target'] = nearest(x,sources)[1]
    x['away'] = x.nearest_target.gt(AWAY)
    x['nearby_peak'] = x.groupby('chrom').center.transform(
        lambda s: pd.concat([s.diff(), -s.diff(-1)],axis=1).min(axis=1)).astype('i4')
    assert (x.nearby_peak>=501).all()
    fafile = W/'reference_data/mm10_full/mm10.fa'
    fields = ['visible','visible75','visible_center','gc','cg','other']
    vals = np.zeros((len(x),len(fields)),np.int16)
    with pysam.FastaFile(str(fafile)) as fa:
        for chr_, ii in x.groupby('chrom').indices.items():
            rec = seq.loc[chr_]
            center = x.center.to_numpy()[ii]
            assert min(center)>325 and max(center)+326<rec.length
            keep = np.unpackbits(np.load(W/f'retained/masking/{chr_}.npy'), count=int(rec.length))
            assert int(keep.sum())==rec.length-rec.N_historical
            g = fa.fetch(chr_).upper().encode()
            assert hashlib.sha256(g).hexdigest()==rec.sha_full
            a = np.frombuffer(g,dtype=np.uint8)
            b = center[:,None]+np.arange(-325,326)
            ok = keep[b]
            un = a[b[:,75:-75]]
            nt_c,nt_g = un==ord('C'),un==ord('G')
            arr = [ok[:,75:-75].sum(1),ok.sum(1),ok[:,225:-225].sum(1),
                   (nt_c|nt_g).sum(1),(nt_c[:,:-1]&nt_g[:,1:]).sum(1),(un==ord('N')).sum(1)]
            vals[ii] = np.column_stack(arr)
            print(chr_,len(ii),int((vals[ii,0]==501).sum()),flush=True)
            del keep,g,a,b,ok,un
    x[fields] = vals
    x['clear'] = x.clean&x.visible.eq(501)
    assert not (x.clear & x.other.gt(0)).any()
    print(x.groupby(['clean','clear','away']).size())
    save(x,OUT/'elements.parquet')
    return x


def states(x):
    z,counts = reference_index()
    np.testing.assert_array_equal(z.access_counts,counts.sum(1,dtype=np.int64))
    z['row'] = z.index
    keep = []
    for s in STATES:
        age = s[:3] if s.startswith('P0') or s.startswith('P1') or s==GC else 'P63'
        u = z[(z.Dev_stage==age)&(z.Cell_type==CELL_TYPES[s])].sort_values('Sex').copy()
        assert len(u)==2 and u.Sex.tolist()==['F','M'] and u.n.sum()>=10
        u['state'] = s
        k = counts[u.row][:,x.order]
        u['clean_signal'] = k[:,x.clean].sum(1)
        u['clear_signal'] = k[:,x.clear].sum(1)
        u['anchor_signal'] = k[:,x.clear&x.away].sum(1)
        keep.append(u)
    s = pd.concat(keep,ignore_index=True)
    write(s,'states.tsv')
    missed = z[(z.Dev_stage=='P63')&~z.key_id.isin(s.key_id)]
    print('P63 omitted',missed[['key_id','n']].to_string(index=False))
    assert missed.groupby('Cell_type').n.sum().max()<10
    write(missed,'p63_omitted.tsv')
    print(s.groupby('state').agg(n=('n','sum'),smallest=('n','min'),signal=('anchor_signal','sum')).to_string())


def sources():
    rows = []
    b = bulk()
    s = readtab(MASKS/'sequence.tsv').set_index('chrom')
    panel = readtab(A/'panel_files.tsv').set_index('file')
    def add(path, role, expect=None):
        digest = sha(path)
        if expect is not None:
            assert digest==expect,(path,digest,expect)
        src = path.relative_to(R).as_posix() if path.is_relative_to(R) else path.as_posix()
        rows.append(dict(source=src,role=role,bytes=path.stat().st_size,sha256=digest,
                         matched_existing_hash=expect is not None))
    add(A/'counts_base.tsv','ATAC metadata')
    add(A/'windows.parquet','candidate 500 bp windows',panel.loc['windows.parquet','sha256'])
    add(A/'ring_early_only.parquet','early-only RING1B summits')
    add(LINEAGE/'cre_coordinates.tsv.gz','autosomal atlas elements')
    add(RAW/'counts.i4','reference counts')
    add(RAW/'samples.tsv','reference metadata')
    add(MASKS/'sequence.tsv','mask and full genome hashes')
    for f in readtab(LINEAGE/'reference_sources.tsv').itertuples():
        add(W/'downloads/lineage'/f.file,'Sarropoulos release',f.sha256)
    for sample in b.itertuples():
        add(relocated(sample.file),sample.name,sample.source)
    for chr_ in AUTO:
        add(W/f'retained/masking/{chr_}.npy',f'{chr_} bit mask',s.loc[chr_,'packed'])
    write(pd.DataFrame(rows),'inputs.tsv')
    write(b[['name','sample','stage','gt','age','sex','collection','assembly','proper','q30','unique','short','nucleosomal','long','file','source']], 'bulk.tsv')
    return s


def main():
    versions()
    seq = sources()
    w,r = tables()
    x = elements(w,r,seq)
    states(x)
    assert len(x[x.away&x.clear])>10000
    print('All checks passed.')


if __name__=='__main__':
    main()
