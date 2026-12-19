# reviews/gu_critique/heldout.py
"""Check transfer using previously unused control spots with higher stringency."""
from collect import META,KEEP,HERE,read,write,hash_file,np,pd,json
from transfer import WORD,RC,STRAND,controls
from common import M
import re

REF=M/'biomodal/emseq/EM-seq/assets/methylation_controls.fa'
PUC='plasmid_puc19c'
LAMBDA='phage_lambda'
SLOTS=['prefix','quarter','half','last_quarter']


def calls(row):
    data=[]
    for j,slot in enumerate(SLOTS):
        root=KEEP/'em_ranges'/(row.run+'_'+slot)
        info=json.loads((root/'complete.json').read_text())
        meta=info['label']
        f=root/'calls.parquet'
        assert hash_file(f)==info['products'][f.name]
        assert meta['reference']==hash_file(REF) and meta['sra_md5']==row.md5
        lo=j*row.spots//4+1
        hi=lo+(2000000 if j==0 else 10000000)-1
        assert lo==meta['start'] and hi==meta['end']
        print(row.run,slot,lo,hi,info['products'][f.name],flush=True)
        d=pd.read_parquet(f,use_threads=False)
        assert d.spot.between(lo,hi).all() and d.errors.max()<=4
        data.append(d.assign(slot=slot))
    all_rows=pd.concat(data,ignore_index=True).sort_values(['spot','mate','cycle'])
    unique=all_rows.drop_duplicates(['name','start','length','reverse'])
    return all_rows[all_rows.spot.isin(unique.spot)].copy()


def filter_calls(d,q,edge):
    valid=(d.phred>=q)&d.cycle.between(edge,150-edge)&d.offset.between(edge,d.length-1-edge)
    return d[valid].drop_duplicates(['spot','offset'])


def annotate(v,ref):
    t=v[v.name.eq(PUC)&v.cg.eq(1)].copy()
    t['dyad']=t.pos0-t.reverse
    idx={word:j for j,word in enumerate(WORD)}
    cw={m.start():idx[''.join(ref[i%len(ref)] for i in range(m.start()-3,m.start()+5))]
        for m in re.finditer('CG',ref)}
    assert len(cw)==173
    t['context']=t.dyad.map(cw)
    t['context']=np.where(t.reverse,RC[t.context],t.context)
    t['dyad_context']=np.minimum(t.context,RC[t.context])
    t['TM']=STRAND[t.context]
    return t


def control_report(v,row,which,rng):
    info=[]
    for name,a in v[v.cg.eq(1)].groupby('name'):
        z=a.groupby('spot').retained.agg(['size','sum'])
        eligible=z[z['size']>=10]
        mixed=(eligible['sum']>0)&(eligible['sum']<eligible['size'])
        # Conditional technical sampling only. Resample retained fragments.
        stats=z[['sum','size']].to_numpy()
        parts=[]
        for _ in range(20):
            draw=rng.integers(len(stats),size=(100,len(stats)))
            y=stats[draw].sum(axis=1)
            parts.extend(y[:,0]/y[:,1]*100)
        info.append(dict(genotype=row.genotype,run=row.run,subset=which,name=name,spots=len(z),
                    calls=len(a),kept=a.retained.sum(),pct=100*a.retained.mean(),eligible=len(eligible),
                    mixed=mixed.sum(),lo=np.percentile(parts,2.5),hi=np.percentile(parts,97.5)))
    return info


def main():
    rng=np.random.default_rng(7630)
    ref=''.join(REF.read_text().split('>'+PUC)[1].split()).upper()
    assert len(ref)==2686
    grouped=[];report=[]
    old=controls('quarter')
    for row in META.query('material=="neurons"').itertuples():
        d=calls(row)
        for which,sel,q,edge in [('quarter',d.slot.isin(SLOTS[:2]),20,10),('heldout',d.slot.isin(SLOTS[2:]),30,15)]:
            v=filter_calls(d[sel],q,edge)
            p=annotate(v,ref)
            report.extend(control_report(v,row,which,rng))
            z=p.groupby(['dyad','pos0','reverse','context','dyad_context','TM']).retained.agg(kept='sum',opportunities='size').reset_index()
            if which=='quarter':
                prev=old[old.run.eq(row.run)][z.columns].sort_values(['dyad','pos0']).reset_index(drop=True)
                pd.testing.assert_frame_equal(prev,z,check_dtype=False,rtol=1.e-9)
            else:
                grouped.append(z.assign(run=row.run,genotype=row.genotype,material=row.material,rep=row.rep))
    output=pd.DataFrame(report)
    print(output.round(3).to_string(index=False))
    assert output.shape[0]==32
    write(output,HERE/'heldout_qc.tsv',float_format='%.9g')
    write(pd.concat(grouped,ignore_index=True),HERE/'heldout.tsv.gz')


if __name__=='__main__':main()
