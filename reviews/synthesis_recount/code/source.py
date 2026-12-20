# reviews/synthesis_recount/code/source.py
"""Point queries against source files and independent interval membership."""
from contextlib import ExitStack
import pysam,pyBigWig
from paths import *

def subset():
    region=pd.read_parquet(D/'panel.parquet')
    u=allocations().query('rot==0 and fold==0')[['row','group','w']]
    k=windows().query("assignment=='w11F'")[['row','group','weight']].rename(columns={'weight':'w'})
    groups=pd.concat([u,k]).merge(region,on='row',validate='one_to_one')
    by=groups.groupby(['chrom','group'])
    high=groups.loc[by.w.idxmax()].copy()
    random=groups.loc[~groups.row.isin(high.row)].sample(38,random_state=1486)
    pick=pd.concat([high.assign(reason='highest'),random.assign(reason='random')])
    assert pick.row.is_unique
    return pick[['row','chrom','start','end','center','group','reason','w']].sort_values(['chrom','start'])

def channels(stack):
    tabs=[]
    legacy=[]
    inputs=[]
    for s in libraries().itertuples():
        folder=P/('quant_CG_adult' if s.stage=='adult' else 'bigwig/quant_CG')
        f=folder/(s.sample_id+'.genome.modc_quant.tsv.gz')
        z=stack.enter_context(pysam.TabixFile(str(f)))
        assert z.header==['# Chrom Start num_modC num_mC num_hmC num_C num_total strand']
        inputs.append(f)
        inputs.append(Path(str(f)+'.tbi'))
        tabs.append(z)
        for a in ['mc','hmc']:
            f=P/('bigwig/bigwig' if s.stage=='adult' else 'bigwig')/a/(s.sample_id+'.genome.'+a+'_bedgraph.bw')
            inputs.append(f)
            legacy.append(stack.enter_context(pyBigWig.open(str(f))))
    tracks=[]
    for k in ['ctrl','mut']:
        f=P/f'new/noncg-combined/nonCG_{k}.bw'
        inputs.append(f)
        tracks.append(stack.enter_context(pyBigWig.open(str(f))))
    fa=stack.enter_context(pysam.FastaFile(str(REF)))
    inputs.extend([REF,Path(str(REF)+'.fai')])
    write(pd.DataFrame([dict(path=str(f),bytes=f.stat().st_size,mtime=f.stat().st_mtime_ns) for f in inputs]),'sources.tsv')
    return fa,tabs,legacy,tracks

def compute(reg,fa,tabs,legacy,tracks):
    c=reg.chrom
    a=min(reg.start,reg.center-12500)
    b=max(reg.end,reg.center+12500)
    sequence=fa.fetch(c,a-2,b+2).upper()
    assert len(sequence)==b-a+4
    # Independent string operations on both orientations.
    ref=np.array([p for p in range(b-a) if sequence[p+2:p+4]=='CG'])
    states=np.full((b-a,16,4),-1,dtype='int32')
    for i,tab in enumerate(tabs):
        for line in tab.fetch(c[3:],int(a-2),int(b+2)):
            name,pos,tot,m,h,uc,all_calls,strand=line.split('\t')
            p=int(pos)-1-a
            if not 0<=p<b-a: continue
            assert strand=='.' and c=='chr'+name and sequence[p+2:p+4]=='CG'
            assert states[p,i,0]==-1
            assert int(m)+int(h)<=int(tot) and int(uc)+int(tot)<=int(all_calls)
            states[p,i]=[int(m),int(h),int(tot),int(uc)]
    den=states[ref,:,2:].sum(2)
    new_support=ref[(den>0).all(axis=1)]
    old_support=np.ones(b-a,dtype=bool)
    for bw in legacy:
        old_support&=np.isfinite(bw.values(c,int(a),int(b),numpy=True))
    cg=new_support[old_support[new_support]]
    assert len(cg)
    em=np.array([bw.values(c,int(a),int(b),numpy=True) for bw in tracks],float).T
    motif=np.full(len(em),'',dtype='U8')
    comp=str.maketrans('ACGT','TGCA')
    for j in np.flatnonzero(np.isfinite(em).all(axis=1)):
        code=sequence[j+2:j+5] if sequence[j+2]=='C' else sequence[j:j+3].translate(comp)[::-1]
        if set(code)<=set('ACGT') and code[0]=='C':
            if code in ['CAC','CTC']:motif[j]=code
            elif code[:2]=='CC':motif[j]='CC'
            elif code[:2]=='CA':motif[j]='other_CA'
    delta=np.arange(a,b)-reg.center
    ranges=dict(core=(delta>=-250)&(delta<250),
                mid=((delta>=-2000)&(delta< -1000))|((delta>=1000)&(delta<2000)),
                outer=((delta>=-12500)&(delta< -3000))|((delta>=3000)&(delta<12500)),
                full=(delta>=reg.start-reg.center)&(delta<reg.end-reg.center))
    output=[]
    for z,keep in ranges.items():
        measured=cg[keep[cg]]
        assert len(measured)
        raw=states[measured]
        depth=raw[:,:,2]+raw[:,:,3]
        perc=100*raw[:,:,:3].astype(float)/depth[:,:,None]
        out=dict(row=reg.row,zone=z,width=keep.sum(),nref=keep[ref].sum(),nCG=len(measured))
        high=(depth>=5).all(1)
        out['nCG5']=high.sum()
        for i in range(16):
            out[f'cov{i}']=depth[:,i].sum()
            out[f'mod{i}']=raw[:,i,2].sum()
            for k,key in enumerate(['M','H','T']):
                out[f'{key}{i}']=np.average(perc[:,i,k])
            out[f'T5_{i}']=np.mean(perc[high,i,2]) if high.any() else np.nan
        for ctx in ['CAC','CC','other_CA','CTC']:
            sub=keep&(motif==ctx)
            out[f'n{ctx}']=sub.sum()
            for i,s in enumerate(['ctrl','mut']):
                out[ctx+'_'+s]=100*em[sub,i].mean() if sub.any() else np.nan
        out['extra_CGs_without_legacy']=keep[new_support].sum()-len(measured)
        output.append(out)
    return output

def main():
    versions()
    chosen=subset()
    write(chosen,'direct_loci.tsv')
    print('Loci by category',chosen.groupby(['reason','group']).size())
    rows=[]
    with ExitStack() as stack:
        src=channels(stack)
        for j,r in enumerate(chosen.itertuples()):
            rows.extend(compute(r,*src))
            if j%20==0:print('processed',j+1)
    d=pd.DataFrame(rows)
    write(d,'direct.tsv.gz')
    diff=[]
    for z,g in d.groupby('zone'):
        ref=pd.read_parquet(D/f'dna_{z}.parquet').set_index('row')
        for key in g.columns.difference(['row','zone','extra_CGs_without_legacy']):
            source=g[key].to_numpy()
            got=ref.loc[g.row,key].to_numpy()
            assert np.array_equal(np.isnan(source),np.isnan(got))
            err=np.abs(source-got)
            diff.append(dict(zone=z,key=key,n=int(np.isfinite(err).sum()),largest=np.nanmax(err),unequal=np.sum(err>1e-5)))
    errors=pd.DataFrame(diff)
    write(errors,'direct_checks.tsv')
    print('Number of records',errors.n.sum(),'largest discrepancy',errors.largest.max())
    print('Extra CGs per zone from release alone',d.groupby('zone').extra_CGs_without_legacy.sum())
    assert not errors.unequal.sum()
    print('Source values recovered.')
if __name__=='__main__':main()
