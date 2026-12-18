# investigations/counts/provenance.py
"""Distinguish two nearby adult releases through integer counts implied by biological QC."""
from pack_counts import *
import json,pysam
from itertools import islice
HERE=Path(__file__).resolve().parent
TAB=HERE/'results'


def records():
    rows=[]
    for name,files in [('run5',list(ADULT.glob('BioQC*/bio*.json'))),
                       ('late_output',list(E.glob('timecourse/outputs_CG_*_timecourse/Results/BioQC*/bio*.json')))]:
        assert files
        for f in files:
            data=json.loads(f.read_text())
            n=data['zarr_summary']['num_contexts']
            assert n==21908008
            cmd=data['provenance']['command']
            prefix=cmd.split('--zarr-path ')[1].split(' ')[0]
            assert ('/late-output/' in prefix)==(name=='late_output')
            for s in data['sample_coverages']:
                if name=='late_output' and s['group']!='P60':continue
                num=s['mean_coverage']*n
                assert abs(num-round(num))<1e-5
                rows.append(dict(sample_id=s['sample_id'],release=name,num_contexts=n,mean=s['mean_coverage'],
                                 inferred=round(num),dataset=prefix,source=str(f.relative_to(P)),sha256=hash_file(f)))
    d=pd.DataFrame(rows)
    assert d.groupby(['sample_id','release']).inferred.nunique().eq(1).all()
    write(d,TAB/'previous_coverage.tsv',float_format='%.16g')
    t=d.drop_duplicates(['sample_id','release']).pivot(index='sample_id',columns='release',values='inferred')
    assert t.shape==(8,2) and t.notna().all().all()
    return t


def other(f):
    # These contigs are used only for the QC fingerprint, not for primary molecular inference.
    out=[]
    with pysam.TabixFile(str(f)) as h:
        for c in h.contigs:
            if c in AUTO_NAMES:continue
            it=iter(h.fetch(c))
            n=0
            total=np.zeros(5,dtype=np.int64)
            while True:
                rows=list(islice(it,100000))
                if not rows:break
                q=np.array([r.split('\t')[2:7] for r in rows],dtype=np.int64)
                assert (q>=0).all() and (q[:,0]>=q[:,1]+q[:,2]).all() and (q[:,4]>=q[:,0]+q[:,3]).all()
                total+=q.sum(axis=0)
                n+=len(q)
            out.append(dict(contig=c,rows=n,num_modC=total[0],num_mC=total[1],num_hmC=total[2],
                            num_C=total[3],num_total=total[4]))
    return out


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--folder',type=Path,default=P/'quant_CG_adult')
    p.add_argument('--from-packed',action='store_true')
    opt=p.parse_args()
    d=records()
    ledger=[]
    for sid in d.index:
        path=get_input(opt.folder,sid)
        alt=other(path)
        ledger.extend(dict(**r,sample_id=sid) for r in alt)
        print('non-autosomal QC counts',sid,len(alt),flush=True)
        if not opt.from_packed:
            for c in AUTO:
                v=np.load(TEMP/f'{sid}_{c}.npy',allow_pickle=False)
                m,h,s,u,a=v[:,1:].sum(axis=0)
                ledger.append(dict(contig=c[3:],sample_id=sid,rows=len(v),num_modC=s,num_mC=m,num_hmC=h,num_C=u,num_total=a))
    z=pd.DataFrame(ledger)
    write(z,TAB/('coverage_ledger_other.tsv' if opt.from_packed else 'coverage_ledger.tsv'))
    q=z.groupby('sample_id').sum(numeric_only=True)
    if opt.from_packed:
        s=read(TAB/'summaries.tsv').set_index('sample_id')
        for k,r in [('num_total','total'),('num_C','unmodified'),('num_modC','mod')]:q[k]+=s[r]
    d['cytosines']=q.num_modC+q.num_C
    d['total']=q.num_total
    for f in ['cytosines','total']:
        for v in ['run5','late_output']:d[f+'_minus_'+v]=d[f]-d[v]
    print(d.to_string())
    write(d.reset_index(),TAB/('source_check_packed.tsv' if opt.from_packed else 'source_check.tsv'))


if __name__=='__main__':main()
