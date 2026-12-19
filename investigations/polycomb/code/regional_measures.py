# investigations/polycomb/code/regional_measures.py
"""Use identical genomic windows to compare independent normal GC H3K27me3 and lab genotype contrasts."""
import regional_grid as grid
from joint import *
from gene_units import stat

ZONES=list(grid.MAP)
DEVELOP=['P7','P12','P21']
PAIRS=[('P7','P21'),('P12','P21'),('P7','P12')]
CHIP=grid.harmonic()
SIGNALS=pd.unique(CHIP[['ip','input_gsm']].to_numpy().ravel()).tolist()
OTHER={'H3K27ac':'ac','H3K9me3':'k9','H3K36me2':'k36','H3K36me3':'k36tri'}
def pcells(data,columns,medians,region,side='both'):
    good,z=grid.pooled(data,region,side)
    a=np.log2(z/medians+.1)
    a[~good]=np.nan
    return jratio(a,columns)

def jratio(a,columns):
    vals={}
    for (mark,age),g in CHIP.groupby(['mark','stage']):
        ip=a[:,[columns.index(k) for k in g.ip]]
        inp=a[:,[columns.index(k) for k in g.input_gsm]]
        if mark=='H3K27me3':
            assert len(g) in [4,5]
            assert g.input_gsm.nunique()==len(g)-1 and g.input_gsm.iloc[0]==g.input_gsm.iloc[1]
            assert g.rep.to_list()==list(range(1,len(g)+1))
            # Average the two IPs that share an input before averaging across input units.
            for q,suffix in [(ip-inp,''),(ip,'_IP'),(inp,'_input')]:
                u=np.column_stack([q[:,:2].mean(axis=1),q[:,2:]])
                split=2 if len(g)==5 else 1
                vals[age+suffix]=u.mean(axis=1)
                vals[age+suffix+'_A']=u[:,:split].mean(axis=1)
                vals[age+suffix+'_B']=u[:,split:].mean(axis=1)
        else:
            assert len(g)==1
            vals[age+'_'+OTHER[mark]]=(ip-inp)[:,0]
    for low,high in PAIRS:
        for k in [v for v in vals if v.startswith(low)]:
            end=k.replace(low,high)
            if end in vals:vals[k.replace(low,high+'m'+low)]=vals[end]-vals[k]
    return vals

def lvalues(data,region,side='both'):
    good,v=grid.pooled(data,region,side)
    cols=grid.LAB
    vals={}
    for age,marks in grid.MARKS_USED.items():
        for mark in marks:
            prefix='e_' if age=='P12' else ''
            key=prefix+mark
            z=v[:,[cols.index(k) for g in ('ctrl','mut') for k in tracknames(mark,g,age)]]
            z[~good]=np.nan
            x=np.log2(1+z)
            c,m=np.split(x,2,axis=1)
            vals[key+'_c']=c.mean(axis=1);vals[key+'_m']=m.mean(axis=1)
            vals[key+'_d']=(m-c).mean(axis=1)
            if mark=='me3':
                for label,sel in [('A',[0,1]),('B',[2,3])]:
                    vals[key+'_c_'+label]=c[:,sel].mean(axis=1)
                    vals[key+'_d_'+label]=(m[:,sel]-c[:,sel]).mean(axis=1)
    return vals

def derive(x):
    public=grid.fetch_data(x,SIGNALS,ZONES)
    lab=grid.fetch_data(x,grid.LAB,ZONES)
    centers=read(TAB/'regional_reference.tsv').pivot(index='chrom',columns='gsm',values='median')
    medians=centers.loc[x.chrom,SIGNALS].to_numpy()
    values={}
    for region in ZONES:
        for side in (['both'] if region in ['zero','center'] else ['both','right','left']):
            prefix=region+'_'+('' if side=='both' else side+'_')
            px=pcells(public,SIGNALS,medians,region,side)
            for k,v in px.items():values[prefix+k]=v
            for k,v in lvalues(lab,region,side).items():values[prefix+k]=v
        if region not in ['zero','center']:
            for col in [k for k in values if k.startswith(region+'_left_')]:
                values[col.replace('_left_','_side_')]=values[col.replace('_left_','_right_')]-values[col]
            for k in [k for k in values if k.startswith('center_')]:
                z=k[7:]
                # Normal gap is flank minus center. Lab focal effect is center minus flank.
                if z.startswith('P'):values[region+'_gap_'+z]=values[region+'_'+z]-values[k]
                else:values[region+'_focal_'+z]=values[k]-values[region+'_'+z]
    y=pd.DataFrame(values)
    assert not np.isinf(y.to_numpy()).any()
    return pd.concat([x.reset_index(drop=True),y],axis=1)

def main():
    x=grid.coords()
    d=derive(x)
    path=grid.FOLDER/'summary.parquet'
    d.to_parquet(path,index=False,compression='zstd')
    print(path,d.shape,path.stat().st_size,hash_file(path))
    for zone in ('center','outer'):
        stage='L' if zone=='center' else 'flank'
        old=pd.read_parquet(RET/'external_me3.parquet',use_threads=False).set_index('landmark').loc[x.landmark]
        for age in DEVELOP:
            np.testing.assert_allclose(d[zone+'_'+age],old[f'{age}_{stage}_pair'],atol=1e-6,rtol=1e-5,equal_nan=True)
    print('Verified P7 P12 P21 pooled input-weighted central and outer enrichments')
    sites=matched('primary')
    descriptive(sites,'primary')

def matched(pop):
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout')
    if pop!='primary':
        a=read_panel(use='all')
        if pop=='gain':d=a[a.direction.eq('gain')&~a.epi_me3].copy().reset_index(drop=True)
        elif pop=='other':d=a[a.epi_ac&a.direction.ne('gain')&~a.epi_me3].copy().reset_index(drop=True)
        elif pop=='public':d=a[a.direction.eq('gain')&a.ext_ac_P60.eq(2)&~a.epi_me3].copy().reset_index(drop=True)
        else:raise ValueError(pop)
    y=pd.read_parquet(grid.FOLDER/'summary.parquet',use_threads=False).set_index('landmark').loc[d.landmark]
    np.testing.assert_array_equal(y.chrom,d.chrom)
    np.testing.assert_array_equal(y.center,d.center)
    cols=list(y.columns.difference(d.columns))
    return pd.concat([d,y[cols].reset_index(drop=True)],axis=1)

def descriptive(x,population):
    cols=['center_P7','center_P12','center_P21','center_P21mP7','center_P21mP12']
    for z in ['near','outer']:
        for f in ['P7','P12','P21','P21mP7','P21mP12']:
            cols.extend([z+'_'+f,z+'_gap_'+f])
        cols.extend([z+'_P21mP7_IP',z+'_P21mP7_input',z+'_P21mP12_IP',z+'_P21mP12_input'])
    outcomes=['me3_d','center_me3_d','near_me3_d','outer_me3_d','near_focal_me3_d','outer_focal_me3_d',
               'center_e_me3_d','center_k36me2_d','center_ub_d','center_ac_d','center_P21mP7_ac','center_P21mP7_k36']
    t=[]
    for k in cols:
        pairs=[(k,u,'response') for u in outcomes]
        pairs.append((k+'_A',k+'_B','agreement'))
        for a,b,label in pairs:
            s=x[['chrom',a,b]].dropna()
            est=stat(s[a].to_numpy(),s[b].to_numpy(),s.chrom.to_numpy(),jk=(b in outcomes[:6] or label=='agreement'))
            t.append(dict(test=label,region=k,x=a,y=b,**est))
    f=pd.DataFrame(t)
    write(f,TAB/f'regional_correlations_{population}.tsv')
    print(f.query("test=='response'").pivot(index='region',columns='y',values='rho')[outcomes[:8]].round(3).to_string())
    print(f[f.test.eq('agreement')][['region','n','rho','low','high']].round(3).to_string(index=False))
    keep=['landmark','chrom','center','held','direction','me3_d','ub_d','ac_d','k36me2_d','e_me3_d']
    if population=='primary':keep+=['early','k36','relative_new','ring_gain']
    data=x[list(dict.fromkeys(keep+outcomes+cols))]
    write(data,TAB/f'regional_summary_{population}.tsv.gz',float_format='%.8g')

if __name__=='__main__':main()
