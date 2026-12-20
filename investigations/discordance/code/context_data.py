# investigations/discordance/code/context_data.py
"""Prepare all previously screened normal-gain windows, independently of response labels."""
from regions import *
from profiles import assay_meta
import pysam

PANEL=W/'retained/acquisition/full_panel.parquet'
LAB=R/'investigations/masking/results/paired_ub_6_genome.parquet'
ZONES_CONTEXT=['core','mid','outer']
SETS=R/'investigations/polycomb/results/acquired_peaks.tsv'

def panel():
    rows=pd.read_parquet(TAB/'regions.parquet').query("panel=='window'").copy()
    ref=['chrom','start','end','n','nref','gc','visible','exon_bp','coding_body_bp','repeats_bp','distal','log_tss','log_cgi',
         'flag_k4','flag_ac_loss','flag_both','flag_ring','flag_atac','gain11','gain12','gain21','gain22',
         'd4','d8','d14','P7','P60','k4_12_ref','ac12_d','k27_12_d','ub12_d','cre_P07_diff','cre_P14_diff','cre_P63_mature',
         'P13_pc','P13_pc_d','adult_pc','adult_pc_d','cov_log','cov_change','log_n','log_nref']
    x=pd.read_parquet(PANEL,columns=ref,use_threads=False)
    a=pd.read_parquet(LAB,use_threads=False)
    assert np.array_equal(x[KEY],rows[KEY]) and np.array_equal(x[KEY[:2]],a[KEY[:2]])
    assert np.array_equal(rows.ref,x.index)
    assert (x.flag_both==(x.flag_k4&x.flag_ring)).all()
    for field in ['row','clean','island','prom']:x[field]=rows[field].to_numpy()
    x['site']=x.index
    x['chr_n']=x.chrom.str[3:].astype(int)
    x['Ub_hi']=a.lab_logFC.gt(.5)&a.lab_coverage.ge(18)
    x['Ub_size']=a.lab_logFC
    x['Ub_level']=np.log2(a.lab_ctrl+.25)
    x['arm']=np.select([x.flag_both&~x.flag_ac_loss,x.flag_ac_loss&~x.flag_both,x.flag_ac_loss&x.flag_both],
                       ['KR','Ac','overlap'],default='other')
    m=assay_meta()
    for zone in ZONES_CONTEXT:
        y=pd.read_parquet(BIG/f'profile/{zone}.parquet',use_threads=False).loc[x.row].reset_index(drop=True)
        assert np.array_equal(y.row,x.row)
        x[zone+'_ok']=(y.nCG>0)&(y.nCAC>0)
        if zone=='core':
            assert np.array_equal(x.n,y.nCG)
            # Reference CpG observed/expected, accounting for different C and G frequencies.
            x['oe']=500*y.nref/(y.nC*y.nG)
        x[zone+'_dCAC']=y.CAC_mut-y.CAC_ctrl
        for i in range(16):
            x[f'{zone}_T{i}']=y['T'+str(i)]
            if i%8<4:x[f'{zone}_H{i}']=y['H'+str(i)]
        x=x.copy()
    x['ok']=x.clean&x.core_ok&x.mid_ok&x.outer_ok
    assert x.loc[x.ok,'oe'].notna().all() and np.isfinite(x.loc[x.ok,'oe']).all()
    x=x.loc[x.ok].copy()
    x['x_fold']=x.chr_n%5
    print('clean panel',len(x))
    # Attach raw log2 signal per kb from unique fragments. Include only selected
    # control and response terms. Store arithmetic log1p levels for K36 tracks.
    mats={}
    for assay,mm in m[m.main].groupby('arm'):
        if assay.endswith(('_gst','k36me3')):continue
        for z,zone in enumerate(TAG:=list(ZONES)):
            if zone not in ['center1k','outer']:continue
            ci=mm['gt'].eq('ctrl').to_numpy()
            yy=[]
            for name,t in mm.iterrows():
                path=BIG/'marks'/f'{name}.npz'
                with np.load(path) as h:
                    assert list(h['zones'])==TAG
                    vals=h['values'][x.row,z].astype('f8')
                    if t.kind=='count':vals*=1.e6/t.lib/(1 if zone=='center1k' else 19)
                    yy.append(vals)
            avg=np.stack(yy,axis=1)
            vals=[np.log2(.25+avg[:,cond].mean(axis=1)) for cond in [ci,~ci]]
            mats[f'{zone}_{assay}_C']=vals[0]
            mats[f'{zone}_{assay}_D']=vals[1]-vals[0]
    x=pd.concat([x,pd.DataFrame(mats,index=x.index)],axis=1)
    x.to_parquet(TAB/'context_input.parquet',index=False,compression='zstd')
    p=read(SETS)
    print('all new me3 landmarks',len(p),'with cross',p.cross.sum())
    print('gain11 and positive U',x.loc[x.gain11&x.Ub_hi,'arm'].value_counts())
    support=pd.read_parquet(TAB/'support.parquet').set_index('row')
    weights=pd.read_parquet(TAB/'weights.parquet')
    y=x.set_index('row')
    features=['oe','nref','gc','Ub_size','distal','island','prom','P7','P60','d4','d8','d14','k4_12_ref','ac12_d','k27_12_d','ub12_d']+list(mats)
    summaries=[]
    for cond in ['original','raw_U']:
        wt=weights[(weights.comparison==cond)&weights.row.isin(support.index[support.windows])]
        assert wt.row.isin(y.index).all()
        for (test,g),sub in wt.groupby(['assignment','group']):
            q=y.loc[sub.row]
            assert q.arm.eq(g).all()
            if cond=='raw_U':assert q.Ub_hi.all()
            for field in features:
                z=q[field].to_numpy('f8')
                ok=np.isfinite(z)
                v=sub.weight.to_numpy()[ok]
                value=np.average(z[ok],weights=v) if ok.any() else np.nan
                summaries.append([cond,test,g,field,len(q),sum(ok),sum(v),value])
    stats=pd.DataFrame(summaries,columns=['comparison','assignment','group','field','n','covered','mass','value'])
    write(stats,TAB/'context_frozen.tsv')
    h=stats.groupby(['comparison','field','group']).value.mean().unstack()
    print(h.loc['raw_U'].round(3).to_string())
    # Only an overlap check. A peak center and a window can be differently positioned.
    wt=weights[weights.comparison.eq('raw_U')]
    out=[]
    for name,sites in [('new_me3',p)]:

        for g in ['KR','Ac']:
            choices={'frozen':y.loc[np.unique(wt.loc[wt.group.eq(g)&wt.row.isin(y.index),'row'])],
                     'pre':x[x.gain11&x.Ub_hi&x.arm.eq(g)]}
            for typ,chosen in choices.items():
                for distance in [0,1000,12500]:
                    loc=sites[['chrom','center']].copy()
                    loc['start']=loc.center-distance
                    loc['end']=loc.center+distance+1
                    out.append([name,g,typ,distance,len(chosen),len(loc),overlap_mask(chosen,loc).sum(),overlap_mask(loc,chosen).sum()])
    write(pd.DataFrame(out,columns=['source','arm','type','distance','n_windows','n_events','windows_hit','events_hit']),TAB/'context_overlap.tsv')
    write(pd.DataFrame([[f,hash_file(f)] for f in [PANEL,LAB,SETS]],columns=['path','sha256']),TAB/'context_sources.tsv')
if __name__=='__main__':panel()
