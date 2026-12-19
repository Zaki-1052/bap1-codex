# investigations/polycomb/code/pif_support.py
"""Locate acquired sites relative to coding and noncoding annotations and independent P7 contacts."""
from events import compare,test_frame,calibrated,classify
from anchors import *
from regions import genes

def as_fragments(x,side):
    return x[[side+'_'+a for a in COLUMNS]].set_axis(COLUMNS,axis=1).drop_duplicates().reset_index(drop=True)

def annotate(d):
    g=genes()
    pos=point(d)
    i,j=find_overlaps(pos,g).T
    hit=g.iloc[j].copy()
    hit['site']=i
    for col in ['name','gene_type']:
        f=hit.groupby('site')[col].agg(lambda u:','.join(sorted(set(u))))
        d['all_'+col]=f.reindex(d.index).fillna('')
    assert d.any_body.eq(overlap_mask(d,g[g.gene_type.eq('protein_coding')])).all()
    # Confirm the coding subset used in the earlier lookup.
    pc=hit[hit.gene_type.eq('protein_coding')].groupby('site').name.agg(lambda u:','.join(sorted(u)))
    d['coding_body_names']=pc.reindex(d.index).fillna('')
    e=read(TAB/'acquired_peaks.tsv').set_index('landmark')
    new=d.relative_new
    assert e.body_names.reindex(d.loc[new,'landmark']).fillna('').to_list()==d.loc[new,'coding_body_names'].to_list()
    d['nearest_name']=''
    d['nearest_type']=''
    for chrom,members in d.groupby('chrom').indices.items():
        f=g[g.chrom==chrom].sort_values(['tss','gene_id'])
        centers=d.center.to_numpy()[members]
        left=np.searchsorted(f.tss.to_numpy(),centers)
        opts=np.column_stack((np.maximum(0,left-1),np.minimum(left,len(f)-1)))
        delta=abs(f.tss.to_numpy()[opts]-centers[:,None])
        best=opts[np.arange(len(centers)),np.argmin(delta,axis=1)]
        np.testing.assert_array_equal(d.tss_dist.to_numpy()[members],delta.min(axis=1))
        d.loc[members,'nearest_name']=f.name.to_numpy()[best]
        d.loc[members,'nearest_type']=f.gene_type.to_numpy()[best]
    d['coding']=d.coding_body_names.ne('')
    d['noncoding_only']=~d.coding&d.all_name.ne('')
    d['lnc']=d.all_gene_type.str.contains('lincRNA')
    d['outside']=d.all_name.eq('')
    d['promoter']=d.tss_dist.le(2000)
    d['lnc_tss']=d.promoter&d.nearest_type.eq('lincRNA')
    d['nc_tss']=d.promoter&d.nearest_type.ne('protein_coding')
    return d

def add_public(d):
    x=pd.read_parquet(RET/'riegman/contacts.parquet',use_threads=False)
    x=x[x.pif_chrom.isin(AUTO)]
    pos=point(d)
    rows=[]
    for kind,y in [('bait',as_fragments(x,'bait')),('pif',as_fragments(x,'pif')),('active_pif',as_fragments(x[x.active],'pif'))]:
        d[kind]=overlap_mask(pos,y)
        d[kind+'_window']=overlap_mask(center_window(d,4001),y)
    d['pif_or_bait']=d.pif|d.bait
    assert not (d.bait&d.pif).any()
    for w in [1,4001]:
        a=center_window(d,w)
        b=x[['pif_'+k for k in COLUMNS]].set_axis(COLUMNS,axis=1)
        ii,jj=find_overlaps(a,b).T
        q=pd.concat([d.iloc[ii][['landmark','relative_new','center','chrom','held']].reset_index(drop=True),x.iloc[jj][['interaction_ID','bait_position','PIF_position','active','interaction_absolute_distance','bait_ensembl_transcript_name']].reset_index(drop=True)],axis=1)
        q['width']=w
        rows.append(q)
    z=pd.concat(rows,ignore_index=True)
    write(z,TAB/'events_pif_links.tsv.gz')
    print(z.groupby(['width','active']).agg(n=('landmark','size'),n_sites=('landmark','nunique'),n_baits=('bait_position','nunique')))
    return d

def main():
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout').reset_index(drop=True)
    assert len(d)==4752 and d.relative_new.sum()==54
    d=add_public(annotate(d))
    flags=['coding','noncoding_only','outside','lnc','promoter','nc_tss','lnc_tss','bait','pif','active_pif','pif_or_bait','pif_window','active_pif_window']
    write(d[['landmark','chrom','center','relative_new','early','k36','all_name','all_gene_type','nearest_name','nearest_type','tss_dist','coding_body_names','tss_dist_coding',*flags]],TAB/'events_all_annotations.tsv.gz')
    rows=[]
    for scope,q in [('all',d),('no_chr9',d[d.chrom.ne('chr9')]),('distal',d[~d.promoter&~d.cgi])]:
        for key in flags:
            if q[key].nunique()!=2:continue
            row=compare(q,q[key],q.relative_new,key,scope)
            row['control_subset_n']=row['n_case']-row['events_case']
            row['control_n']=len(q)-q.relative_new.sum()
            row['new_n']=q.relative_new.sum()
            for mark in ['me3_d','ring_d','k36me2_d']:
                row[mark+'_present']=q.loc[q[key],mark].median()
                row[mark+'_absent']=q.loc[~q[key],mark].median()
            rows.append(row)
    z=pd.DataFrame(rows)
    write(z,TAB/'events_annotations_summary.tsv')
    print(z.query("subset=='all'")[['endpoint','events_case','n_case','events_other','n_other','rr','rr_lo','rr_hi','me3_d_present','me3_d_absent']].round(3).to_string(index=False))
if __name__=='__main__':main()
