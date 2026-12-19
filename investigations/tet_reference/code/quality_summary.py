# investigations/tet_reference/code/quality_summary.py
"""Count unrestricted and Q20 exact calls by allele, cycle and region.
These are sensitivities in R1 prefixes; do not treat unmatched means as true H.
"""
from direct import *
from raw import RUNS
import re

def extract(run,lab):
    pos,flags,read_id=np.fromfile(K/f'{run}.qual','<u4').reshape(-1,3).T
    qual=flags>>24
    chrom=flags&255
    s=(flags>>8)&1
    y=(flags>>9)&1
    offset=(flags>>16)&255
    d=pd.DataFrame(dict(chrom=chrom,pos=pos,strand=s,offset=offset,read_id=read_id,quality=qual,y=y))
    high=d[d.quality>=20]
    if run in RUNS:

        v=np.fromfile(K/f'{run}.strict','u1')
        # Simpler comparison against the independent raw prefix event stream.
        ev=np.fromfile(K/f'{run}.calls','<u4').reshape(-1,3)[v==1]
        key=(ev[:,1] & np.uint32(0x00ff03ff))
        assert np.array_equal(pos[qual>=20],ev[:,0])
        assert np.array_equal(read_id[qual>=20],ev[:,2])
        assert np.array_equal(flags[qual>=20]&np.uint32(0x00ffffff),key)
        print('ENA and original check',run,len(ev))
    else:
        log=(T/'logs'/f'stream_{run[-3:]}.log').read_text()
        n=int(re.search(r' 7000000 spots, (\d+) R1',log).group(1))
        assert len(high)==n
    return d

def summarize(run,label,x,q):
    cols=['pos','strand','offset']
    x['selected']=x.quality>=20
    x['first']=~x.duplicated(['chrom']+cols)
    x['first_q']=x.selected&~x.duplicated(['chrom','selected']+cols)
    masklist=[]
    for k,x1 in x.groupby('chrom'):
        chrom='chr'+str(k)
        x1=x1.sort_values('pos').copy()
        x1['C20']=x1.y*x1.selected
        sel=q[q.chrom==chrom]
        for (group,win),ids in indexsets(x1.pos.to_numpy(),sel):
            z=x1.iloc[ids].copy()
            z['group']=group;z['window']=win
            masklist.append(z)
    d=pd.concat(masklist,ignore_index=True)
    cyc=x.groupby(['offset','y']).selected.agg(['sum','size','mean']).reset_index().assign(run=run)
    summaries=[]
    for (group,win),r in list(d.groupby(['group','window']))+[(('autosomes','all'),x)]:
        for dedup,g,h in [('none',r,r[r.selected]),('first',r[r['first']],r[r.first_q])]:
            if not len(h):continue
            summaries.append(dict(run=run,label=label,group=group,window=win,dedup=dedup,
                n_all=len(g),C_all=g.y.sum(),n_Q20=len(h),C_Q20=h.y.sum(),p_C_all=g.y.mean(),p_C_Q20=h.y.mean(),
                retain_C=h.y.sum()/g.y.sum() if g.y.sum() else np.nan,retain_T=(1-h.y).sum()/(1-g.y).sum() if (1-g.y).sum() else np.nan,
                shift_pp=100*(h.y.mean()-g.y.mean())))
    return pd.DataFrame(summaries),cyc

def main(runs,suffix):
    w=targets()
    q=w[w.group.isin(['pc_late','pc_early','pc_both','long_both','long_neither','frank_late','gc_late_pc_late'])]
    res=[];cy=[]
    for run in runs:
        label=RUNS.get(run,LABELS[ORDER.index(run)])
        d=extract(run,label)
        tbl,cycle=summarize(run,label,d,q)
        res.append(tbl);cy.append(cycle)
    out=pd.concat(res,ignore_index=True)
    print(out.query("group=='autosomes'").round(4).to_string(index=False))
    print(out.query("dedup=='first'").pivot(index=['group','window'],columns='label',values='shift_pp').round(2).to_string())
    write(out,O/f'quality_impact{suffix}.tsv')
    write(pd.concat(cy),O/f'quality_cycles{suffix}.tsv')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--wt1',action='store_true')
    args=ap.parse_args()
    main(ORDER[:4] if args.wt1 else ORDER,'_WT1' if args.wt1 else '')
