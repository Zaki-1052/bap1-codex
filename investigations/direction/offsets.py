# investigations/direction/offsets.py
"""Test nearby specificity for the Bap1, Dnmt3a and age strand effects.

Use identical sites for each candidate shifted sequence. None of the
offsets can overlap the central 8-mer. Compare them quantitatively as a
set, including the +21 control that prompted this analysis.
"""
from pilot_all import *
from summarize import ranges
from same_sites import measure as li_read
from grid import motifs
import pysam

DISTANCE=[8,12,16,21,30,45,60,100,200]
SHIFTED=[k*sign for k in DISTANCE for sign in [-1,1]]
PARAMS=['intercept','A','B','TM','D1','shift_A','shift_TM']


def features(d):
    words,comp,profile,limits=pref.load()
    act=strand_profiles(np.arange(4096))
    ref=read(tiles.MASK/'sequence.tsv').set_index('chrom')
    codes=np.full((len(d['pos']),len(SHIFTED)),-1,dtype='i2')
    with pysam.FastaFile(str(FA)) as f:
        for i,c in enumerate(AUTO,1):
            part=np.flatnonzero(d['chrom']==i)
            pos=d['pos'][part].astype('i8')
            seq=f.fetch(c).upper().encode()
            assert hashlib.sha256(seq).hexdigest()==ref.at[c,'sha_full']
            np.testing.assert_array_equal(motifs(seq,pos,words),d['code'][part])
            for j,dist in enumerate(SHIFTED):
                codes[part,j]=motifs(seq,pos+dist,words)
            np.testing.assert_array_equal(codes[part,SHIFTED.index(21)],d['shift'][part])
    base=act[d['code']][:,[0,1,2,6]]
    shifts=act[:,[0,2]][codes].reshape(len(base),-1)
    full=codes.min(1)>=0
    shifts[~full]=np.nan
    return np.column_stack([np.ones(len(base)),base,shifts]),full


def periods(counts):
    dep=counts[...,1]
    prob=np.divide(100.*counts[...,0],dep,out=np.full(dep.shape,np.nan),where=dep>0)
    return prob,dep


def measurements(d):
    w,n=periods(d['WGBS'])
    lt,valid=li_read(d,'Li39')
    lt=lt.reshape(-1,4,2,2)
    ok=d['exact']&(n.min((1,2))>0)&(lt[:,:,:,1].min((1,2))>0)&valid
    # Same dyads for two samples in each condition and both experiments.
    for label,mat in [('He',w),('Li',100.*lt[:,:,:,0])]:
        a=mat[:,:,0]-mat[:,:,1]
        for j in [0,1]:
            yield label,str(j+1),ORDER,ok,a[:,j+2]-a[:,j]
    q,t=periods(d['pilot'])
    assert index('pilot')==ROSTER
    for b,(ctrl,mut) in PAIR.items():
        use=[s for s in ORDER if int(s[1])!=b]
        for name,id0 in [('control',ctrl),('mutant',mut)]:
            y=q[:,id0,0]-q[:,id0,1]
            yield name,str(b),use,t[:,id0,:].min(1)>0,y
        lab=d['lab'][:,8:,0].reshape(len(q),2,2,2).astype(float).mean(2)[:,:,2-b]
        common=np.minimum(t[:,ctrl],t[:,mut])
        delta=q[:,mut]-q[:,ctrl]
        for tag,expected in [('common_adjusted',lab[:,1]-lab[:,0]),('common_raw',np.zeros(len(q)))]:
            y=transform(delta,common,expected)
            yield tag,str(b),use,common.max(1)>0,y


def regress(x,y,chrom):
    n=x.shape[1]
    assert n==5+2*len(SHIFTED)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    loc=np.searchsorted(chrom,np.arange(1,21))
    assert loc[0]==0 and loc[-1]==len(y) and np.all(np.diff(chrom.astype(int))>=0)
    total=np.stack([x[l:r].T@np.column_stack([x[l:r],y[l:r]]) for l,r in zip(loc[:-1],loc[1:])])
    a=total.sum(0,keepdims=True)
    moments=np.concatenate([a,a-total])
    out=[]
    for i,offset in enumerate(SHIFTED):
        t=[*range(5),5+2*i,6+2*i]
        xx=moments[:,t][:,:,t]
        xy=moments[:,t,-1:]
        assert np.linalg.cond(xx).max()<1e4
        b=np.linalg.solve(xx,xy)[:,:,0]
        if offset==21:
            np.testing.assert_allclose(b[0],np.linalg.lstsq(x[:,t],y,rcond=None)[0],atol=1.e-7)
        out.append(b)
    return np.stack(out,axis=1)


def main():
    d=data(fields=['pos','chrom','masks','code','shift','lab','grid','exact'],stages=['pilot','WGBS'])
    x,full=features(d)
    print('ambiguous flanks',int((~full).sum()),len(full),flush=True)
    rows=[];effect={};support=[]
    for name,pair,screens,use,y in measurements(d):
        for screen in screens:
            for group in ['gain','loss']:
                sel=d['sets'][group,screen]&use
                valid=sel&full
                info=dict(source=name,pair=pair,group=group,screen=screen,
                   n=int(sel.sum()),complete=int(valid.sum()))
                support.append(info)
                coef=regress(x[valid],y[valid],d['chrom'][valid])
                effect[name,pair,group,screen]=coef
        print('fit',name,pair,flush=True)
    for (source,pair,group,screen),a in list(effect.items()):
        if source=='mutant':
            effect['pilot',pair,group,screen]=a-effect['control',pair,group,screen]
    for (source,pair,group,screen),a in list(effect.items()):
        if group=='gain':
            effect[source,pair,'gain_minus_loss',screen]=a-effect[source,pair,'loss',screen]
    summaries=[]
    for source in sorted({k[0] for k in effect}):
        for group in ['gain','loss','gain_minus_loss']:
            for label in ['1','2','both']:
                v=np.stack([z for (s,k,g,h),z in sorted(effect.items()) if s==source and
                                    g==group and (k==label or label=='both')])
                assert v.shape[0]==(4 if source in ['He','Li'] else 2)*(1+(label=='both'))
                summaries.append(v.mean(0))
                num=ranges(v)
                for j,offset in enumerate(SHIFTED):
                    rows.append(dict(source=source,pair=label,group=group,offset=offset,
                      index=len(summaries)-1,**{p+(('_'+k) if k!='value' else ''):m[j,i]
                            for i,p in enumerate(PARAMS) for k,m in num.items()}))
    z=pd.DataFrame(rows)
    tab=[]
    for (source,pair,group),w in z.groupby(['source','pair','group']):
        v=summaries[w['index'].unique().item()]
        center=v[:,:,1].mean(axis=1)
        shifts=v[:,:,5]
        diff=center-shifts.mean(1)
        compare=ranges(diff[None])
        tab.append(dict(source=source,pair=pair,group=group,
                center=center[0],center_min=w.A.min(),center_max=w.A.max(),
                control_min=w.shift_A.min(),control_max=w.shift_A.max(),
                control_mean=w.shift_A.mean(),control_median=w.shift_A.median(),
                n_controls=len(w),n_more_negative=int((w.shift_A<=center[0]).sum()),
                n_as_large=int((w.shift_A.abs()>=abs(center[0])).sum()),
                center_vs_control_mean=compare['value'],lo=compare['lo'],hi=compare['hi']))
    result=pd.DataFrame(tab)
    if full.all():
        old=read(TAB/'pilot_effects.tsv.gz').query("group=='gain' and mode=='both_strands' and metric=='A' and result=='mutant_minus_control' and response=='pilot'")
        ref=z.query("group=='gain' and source=='pilot' and pair=='both' and offset==21")
        np.testing.assert_allclose(ref.A.item(),old.value.item(),atol=1.e-7)
        print('21bp estimate reproduces pilot regression',ref.A.item())
    write(pd.DataFrame(support),TAB/'offsets_support.tsv')
    write(z,TAB/'offsets.tsv.gz',float_format='%.12g')
    write(result,TAB/'offset_controls.tsv',float_format='%.12g')
    h=store(TAB/'offsets.npz',dict(values=np.stack(summaries),terms=PARAMS,offsets=SHIFTED))
    print('omissions',h,flush=True)
    print(result.query("group=='gain'").round(3).to_string(index=False))


if __name__=='__main__':main()
