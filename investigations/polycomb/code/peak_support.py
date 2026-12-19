# investigations/polycomb/code/peak_support.py
"""Verify control and mutant consensus membership from independent source peak lists."""
from anchors import *
import subprocess,shlex,io
from measure import binned_average,get_signal

BIN=Path(os.environ["MARINER"])/'bin/bedtools'
def build(files,n):
    inputs=[]
    for f in files:
        x=bed(f).sort_values(COLUMNS)
        dst=SCRATCH/f'source{len(inputs)}.bed'
        write(x,dst,header=False)
        inputs.append(str(dst))
    cmd=[str(BIN),'multiinter','-i',*inputs]
    raw=subprocess.run(cmd,check=True,capture_output=True)
    if raw.stderr:print(raw.stderr.decode()[:300])
    z=pd.read_csv(io.BytesIO(raw.stdout),header=None,sep='\t')
    q=z[z[3]>=n].iloc[:,:3]
    fn=SCRATCH/'repeated.bed'
    write(q,fn,header=False)
    out=subprocess.run([str(BIN),'merge','-i',str(fn)],check=True,capture_output=True)
    if out.stderr:print(out.stderr.decode()[:300])
    y=pd.read_csv(io.BytesIO(out.stdout),names=COLUMNS,sep='\t')
    return y[(y.end-y.start)>=150].reset_index(drop=True)

def main():
    ref=read_panel(window='local',use='all')[['landmark','chrom','center','direction','epi_ac','epi_me3','epi_me3_mut','held']].copy()
    points=point(ref)
    subprocess.run([str(BIN),'--version'],check=True)
    comp=[];files=[]
    for mark,term in [('me3','K27me3'),('ac','K27ac')]:
        name=DPA/f'samplesheets/{term}samples_instance.csv'
        sheet=pd.read_csv(name)
        files.append(name)
        for gt in ('ctrl','mut'):
            subset=sheet[sheet.Condition==gt]
            paths=[Path(p) for p in subset.Peaks]
            assert all(p.is_file() for p in paths)
            assert len(paths)==(4 if mark=='me3' else 5)
            ext=one(CONS.parent,f'230927*_{gt}_H3{term}_*stringent*bed')
            files.extend(paths+[ext])
            base=bed(PATHS[f'epi_{mark}'+('_mut' if gt=='mut' else '')])
            flags=overlap_mask(points,base)
            if mark=='me3' or gt=='ctrl':
                assert np.array_equal(ref[f'epi_{mark}'+('_mut' if gt=='mut' else '')],flags)
            main_mask=np.column_stack([overlap_mask(points,bed(p)) for p in paths]).sum(axis=1)
            ref[f'{term}_{gt}_support']=main_mask
            ref[f'{term}_{gt}_extra']=overlap_mask(points,bed(ext))
            for version,sources in [('samplesheet',paths),('including_P56',paths+[ext])]:
                z=build(sources,2)
                zset=pd.MultiIndex.from_frame(z)
                bset=pd.MultiIndex.from_frame(base)
                hits=overlap_mask(points,z)
                comp.append(dict(mark=mark,genotype=gt,source=version,nfiles=len(sources),n_original=len(base),n_rebuilt=len(z),
                    n_exact=zset.isin(bset).sum(),n_summits=len(ref),n_disagree=int((flags!=hits).sum()),
                    support_below_two=int((flags&(main_mask<2)).sum())))
                if version=='samplesheet':ref[f'{term}_{gt}_rebuild']=hits
    print(pd.DataFrame(comp).to_string(index=False))
    write(pd.DataFrame(comp),TAB/'consensus_coverage.tsv')
    write(pd.DataFrame([dict(path=p,size=p.stat().st_size,sha256=hash_file(p)) for p in sorted(set(files))]),TAB/'consensus_sources.tsv')
    write(ref,TAB/'consensus_sites.tsv.gz')

def reference():
    # Historical late H3K27me3 peaks, independent of the Bap1 tracks. Avoid peak shape selection by using midpoints.
    q=bed(PATHS['normal_me3'])
    q=q[q.chrom.isin(AUTO)].copy().reset_index(drop=True)
    q['center']=(q.start+q.end-1)//2
    q=q[clean(q).clean&clean(center_window(q,4001)).clean&~overlap_mask(center_window(q,4001),bed(GAPS))].reset_index(drop=True)
    q['also_P60']=overlap_mask(point(q),bed(PATHS['P60_me3']))
    q['active_reference']=overlap_mask(point(q),bed(PATHS['normal_ac']))
    loc=center_window(q,4001)
    for k in tracknames('me3','ctrl')+tracknames('me3','mut'):
        y=np.empty(len(q))
        for c,i in q.groupby('chrom').indices.items():
            u=loc.iloc[i]
            y[i]=binned_average(get_signal(c,k),u.start.to_numpy(),u.end.to_numpy())
        q[k]=y
    q['held']=q.chrom.isin(HOLDOUT)
    write(q,TAB/'late_reference.tsv.gz',float_format='%.9g')
    print('historical late reference',len(q),'P60',int(q.also_P60.sum()))
if __name__=='__main__':main();reference()
