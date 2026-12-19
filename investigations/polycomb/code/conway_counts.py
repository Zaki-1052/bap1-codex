# investigations/polycomb/code/conway_counts.py
"""Check agreement with deposited mouse ESC peaks and count the 5-kb genome grid."""
from conway_align import MARKER,READ_DATA,STRATA
from conway_paths import PROFILE, PRODUCTS, REFERENCE_FILE
from conway_bins import *
import argparse,json

BASE=PRODUCTS/'counts'
BASE.mkdir(exist_ok=True)
METHODS=['all','distinct','half_A','half_B']
PHASE={'pilot':['first'],'first':['first'],'rescue':['first','rescue'],'all':['first','rescue','cofactors']}

def measured(r):
    proof=READ_DATA/(r.run_accession+'_complete.json')
    metadata=json.loads(proof.read_text())
    if PROFILE=='full':
        assert metadata['profile']==PROFILE and metadata['reference_sha']==hash_file(REFERENCE_FILE)
    path=MARKER/(r.run_accession+'.parquet')
    assert metadata['sha256']==hash_file(path) and metadata['title']==r.title and metadata['gsm']==r.gsm
    blocks=json.loads((READ_DATA/(r.run_accession+'_blocks.json')).read_text())['byblock']
    assert sum(blocks['mouse'])==metadata['mouse_only'] and sum(blocks['fly'])==metadata['fly_only']
    assert sum(blocks['auto'])==metadata['autosomes'] and sum(blocks['kept'])==metadata['unique_endpoints']
    return metadata,path,blocks

def diagnose(r,table,peaks):
    if r.gsm not in peaks.index:
        assert r.mark in ['input','ac_input']
        return {}
    row=peaks.loc[r.gsm]
    path=SRC/'peaks'/Path(row.file).name
    assert hash_file(path)==row.sha256
    d=bed(path)
    d=d[d.chrom.isin(AUTO)].copy().sort_values(COLUMNS).reset_index(drop=True)
    # Union areas when a narrow-peak file contains overlapping intervals.
    fresh=d.chrom.ne(d.chrom.shift())|d.start.gt(d.groupby('chrom').end.cummax().shift())
    extent=d.groupby(fresh.cumsum()).agg(chrom=('chrom','first'),start=('start','min'),end=('end','max')).reset_index(drop=True)
    assert (counts(extent,extent)==1).all()
    occupied=0;covered=0
    for c,j in table.groupby('ch').indices.items():
        part=d[d.chrom.eq('chr'+str(c))]
        mid=np.sort(table.mid.to_numpy()[j])
        n=np.searchsorted(mid,part.end)-np.searchsorted(mid,part.start)
        covered+=int((n>0).sum())
        other=extent[extent.chrom.eq('chr'+str(c))]
        occupied+=int((np.searchsorted(mid,other.end)-np.searchsorted(mid,other.start)).sum())
    bp=int((extent.end-extent.start).sum())
    total=sum(LENGTHS[c] for c in AUTO)
    assert bp>0 and occupied<=len(table)
    return dict(called=len(d),nonzero=covered,bp_called=bp,n_in_peaks=occupied,
                peak_fraction=occupied/len(table),peak_bp_fraction=bp/total,coverage_ratio=(occupied/len(table))/(bp/total))

def count_one(grid,r,peaks):
    info,path,blocks=measured(r)
    out=BASE/(r.gsm+'.npz');proof=BASE/(r.gsm+'.json')
    if proof.is_file():
        saved=json.loads(proof.read_text())
        assert saved['code']==hash_file(Path(__file__)) and saved['grid']==hash_file(BINS)
        assert saved['source']==info['sha256'] and saved['sha']==hash_file(out)
        return saved
    d=pd.read_parquet(path,use_threads=False)
    assert len(d)==info['autosomes'] and d.ch.between(1,19).all()
    np.testing.assert_array_equal(d.duplicated(['ch','left','span']).to_numpy(),d.duplicate)
    assert (~d.duplicate).sum()==info['unique_endpoints']
    np.testing.assert_array_equal(np.bincount(d.stratum,minlength=STRATA),blocks['auto'])
    d['mid']=d.left.astype('i8')+(d.span.astype('i8')-1)//2
    flag=d.stratum.mod(2).eq(0).to_numpy()
    take={'all':np.ones(len(d),bool),'distinct':~d.duplicate.to_numpy(),'half_A':flag,'half_B':~flag}
    signal={k:np.zeros(len(grid),dtype='i4') for k in METHODS}
    per_chr=d.groupby('ch').indices
    checks=0
    for c,i in grid.groupby('chrom').indices.items():
        j=per_chr[int(c[3:])]
        v=d.mid.to_numpy()[j]
        assert v.max()<LENGTHS[c] and v.min()>=0
        for label,keep in take.items():
            y=v[keep[j]]
            tally=np.bincount(y//WIDTH,minlength=len(i))
            assert tally.sum()==len(y)
            signal[label][i]=tally[:len(i)]
            for k in [len(i)//3,len(i)//2]:
                direct=np.sum((y>=grid.start.iat[i[k]])&(y<grid.end.iat[i[k]]))
                assert direct==signal[label][i[k]]
                checks+=1
    np.testing.assert_array_equal(signal['all'],signal['half_A']+signal['half_B'])
    assert np.all(signal['all']>=signal['distinct'])
    np.savez_compressed(out,**signal)
    ok=~grid.masked.to_numpy()
    attr=dict(gsm=r.gsm,run=r.run_accession,source=info['sha256'],code=hash_file(Path(__file__)),
              grid=hash_file(BINS),sha=hash_file(out),n_bins=len(grid),unmasked=int(ok.sum()),
              placed=int(signal['all'].sum()),usable=int(signal['all'][ok].sum()),zero=int((signal['all'][ok]==0).sum()),
              mean=float(signal['all'][ok].mean()),checks=checks,**diagnose(r,d,peaks))
    proof.write_text(json.dumps(attr,indent=2))
    return attr

def run(phase):
    if PROFILE=='hard' and phase!='pilot':
        raise ValueError('The hard reference only has the two initial library profiles')
    x=read(ROSTER)
    x=x[x.phase.isin(PHASE[phase])].reset_index(drop=True)
    if phase=='pilot':x=x.iloc[:2].copy()
    times={'pilot':2,'first':29,'rescue':43,'all':61}
    assert len(x)==times[phase]
    peaks=read(TAB/'conway_peak_sources.tsv').set_index('gsm')
    d=pd.read_parquet(BINS,use_threads=False)
    records=[]
    for r in x.itertuples(index=False):
        z=count_one(d,r,peaks)
        meta,_,blocks=measured(r)
        print(r.gsm,r.title,z['usable'],'unmasked',z.get('coverage_ratio','input'),flush=True)
        records.append({**meta,**z,'fly_min':min(blocks['fly']),'fly_max':max(blocks['fly']),
           'n_A':int(np.sum(blocks['auto'][::2])),'n_B':int(np.sum(blocks['auto'][1::2]))})
    note=pd.DataFrame(records)
    keep=['gsm','mouse_only','fly_only','autosomes','unique_endpoints']
    merged=note.merge(note[keep].add_prefix('input_'),left_on='input',right_on='input_gsm',validate='m:1',how='left')
    assert merged.input_gsm.notna().all()
    merged['mouse_to_fly']=merged.mouse_only/merged.fly_only.where(merged.fly_only>0)
    merged['control_ratio']=merged.input_mouse_only/merged.input_fly_only.where(merged.input_fly_only>0)
    merged['rx']=merged.mouse_to_fly/merged.control_ratio.where(merged.control_ratio>0)
    merged['spike_support']=merged[['fly_only','input_fly_only']].min(axis=1)
    print(merged[['gsm','title','autosomes','fly_only','fly_min','both_unique','rx']].round(4).to_string(index=False))
    tag='hard_pilot' if PROFILE=='hard' else phase
    write(merged,TAB/f'conway_{tag}_qc.tsv')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('phase',choices=list(PHASE))
    run(p.parse_args().phase)
