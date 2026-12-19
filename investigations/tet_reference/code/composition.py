# investigations/tet_reference/code/composition.py
"""Separate changes in H associated arithmetically with pool size and composition."""
from genes import *
def quantity(components):
    h0,m0,h1,m1=components.T
    s0=h0+m0;s1=h1+m1
    f0=h0/s0;f1=h1/s1
    pool=.5*(f0+f1)*(s1-s0)
    share=.5*(s0+s1)*(f1-f0)
    assert np.allclose(pool+share,h1-h0)
    return dict(h0=h0,h1=h1,s0=s0,s1=s1,f0=f0*100,f1=f1*100,
                change_s=s1-s0,change_h=h1-h0,change_share=(f1-f0)*100,
                from_pool=pool,from_share=share)

def summarize(sub,meta):
    samples=[]
    g,_=primary()
    e=read(O/'elements.tsv.gz')
    genes=dict(gene_groups(g))
    anchors=dict(panels(e))
    for name in ['long_both','long_neither','shorter_both','pc_late','pc_early','pc_both','frank_late','frank_early','gc_late_pc_late','atac_loss']:
        isgene=name in genes
        regions=genes[name] if isgene else anchors[name]
        windows=['gene'] if isgene else ['core','flank']
        samples_by={w:sub[sub.window==w].set_index('id') for w in windows}
        ids=regions.index[regions]
        for w,z in samples_by.items():ids=ids.intersection(z.index)
        if len(ids)<25:continue
        for w,z in samples_by.items():
            z=z.loc[ids]
            for source,cols in [('raw',['obsWT_h','obsWT_m','obsTK_h','obsTK_m']),
                                ('published',['wt_h','wt_m','tk_h','tk_m']),
                                ('lab',['aC_h','aC_m','aK_h','aK_m'])]:
                x=z[cols]
                d=x.groupby(z.chrom).sum().reindex(AUTO,fill_value=0)
                n=x.groupby(z.chrom).size().reindex(AUTO,fill_value=0)
                if (n>0).sum()<10:continue
                draws=np.vstack([np.ones(19),BOOT])
                avg=(draws@d.to_numpy())/(draws@n.to_numpy())[:,None]
                assert (avg[:,[0,2]]+avg[:,[1,3]]>0).all()
                for term,values in quantity(avg).items():
                    lo,hi=np.quantile(values[1:],[.025,.975])
                    samples.append(dict(**meta,group=name,window=w,source=source,term=term,n=len(ids),estimate=values[0],lo=lo,hi=hi))
    # Also characterize signed ratios for long genes with measurable sums.
    z=sub[sub.window=='gene'].set_index('id')
    rows=[]
    for tag in ['long_both','long_neither','long','all']:
        mask=genes[tag]
        p=z.loc[z.index.intersection(mask.index[mask])]
        for threshold in [1,25,50]:
            x=p.loc[p.n>=threshold]
            valid=(x.obsWT_s>0)&(x.obsTK_s>0)&((x.aC_h+x.aC_m)>0)&((x.aK_h+x.aK_m)>0)
            if valid.sum()<25:continue
            x=x[valid]
            y=100*(x.obsTK_h/x.obsTK_s-x.obsWT_h/x.obsWT_s)
            b=100*(x.aK_h/(x.aK_h+x.aK_m)-x.aC_h/(x.aC_h+x.aC_m))
            rows.append(dict(**meta,group=tag,minimum=threshold,n_selected=(p.n>=threshold).sum(),n=len(x),negative_estimate=((x.obsWT_h<0)|(x.obsTK_h<0)).sum(),
                             median_tko=y.median(),median_bap=b.median(),n_tko_loss=(y< -1e-6).sum(),n_bap_loss=(b< -1e-6).sum(),n_both_loss=((y< -1e-6)&(b< -1e-6)).sum(),
                             n_tko_gain=(y>1e-6).sum(),n_bap_gain=(b>1e-6).sum(),rho=spearmanr(y,b).statistic))
    return samples,rows

if __name__=='__main__':
    rows=[];sign=[]
    for name in ['both','WT1','WT2']:
        x=pd.read_parquet(K/f'same_regions_{name}.parquet',filters=[('mode','=','r1_or_r2')])
        for support,v in x.groupby('support'):
            a,b=summarize(v,dict(control=name,support=support));rows+=a;sign+=b
    table=pd.DataFrame(rows)
    write(table,O/'composition.tsv.gz')
    write(pd.DataFrame(sign),O/'share_signs.tsv')
    print(table.query("support=='matched6' and group in ['pc_late','long_both','gc_late_pc_late','frank_late']").pivot(index=['group','window','source'],columns='term',values='estimate').round(2).to_string())
