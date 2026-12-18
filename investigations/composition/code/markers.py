# investigations/composition/code/markers.py
"""Learn independent cell-type marker groups on fixed 2.5 kb tiles of common dyads."""
from panel import *
from scipy.sparse import save_npz,load_npz

SIZE=2500
PER=500
BASE=DEST/"marker_weights.npz"
MAJOR=NAMES[:6]

def grid_table():
    ref=get_grid()
    starts=(ref%SHIFT)//SIZE*SIZE + (ref//SHIFT)*SHIFT
    index,first,n=np.unique(starts,return_index=True,return_counts=True)
    frame=pd.DataFrame({'chrom':['chr'+str(c) for c in index//SHIFT],'start':index%SHIFT,'n':n})
    frame["end"]=frame.start+SIZE
    frame["first"]=first
    frame["block"]=(index//SHIFT)*10000+frame.start//100000
    good=(n>=10)&(frame.end<=frame.chrom.map(LENGTHS))
    frame=frame.loc[good].copy()
    for z in blacklists().values():
        frame=frame.loc[~overlap_mask(frame,z)]
    frame=frame.reset_index(drop=True)
    # Remove all ATAC intervals and all early/late reference DHSs, including below-threshold sites.
    avoid=[]
    for q in [pd.read_parquet(W/'retained/spatial/atac.parquet'),
              pd.read_parquet(W/'retained/development/frank/anchors.parquet',columns=['chrom','center']),
              pd.read_parquet(W/'retained/spatial/ub.parquet')]:
        avoid.append(q.assign(start=q.center-2000,end=q.center+2001)[COLUMNS])
    frame['away']=~overlap_mask(frame,pd.concat(avoid))
    print("Tiles",len(index),len(frame),frame.away.sum(),flush=True)
    assert np.array_equal(ref[frame['first']]%SHIFT//SIZE,frame.start.values//SIZE)
    return frame

def tile_counts(tiles,name,h):
    arr=get_counts(name,h)
    first=tiles['first'].to_numpy()
    end=first+tiles.n.to_numpy()
    cs=np.zeros(len(arr)+1,dtype="i8")
    for i,k in enumerate(["m","n"]):
        np.cumsum(arr[:,i],dtype='i8',out=cs[1:])
        tiles[f"{name}_{h}_{k}"]=(cs[end]-cs[first]).astype('i4')

def chosen(tiles,h):
    k=len(NAMES)
    m=tiles[[f"{c}_{h}_m" for c in NAMES]].to_numpy(float)
    n=tiles[[f"{c}_{h}_n" for c in NAMES]].to_numpy(float)
    # A weak shrinkage to the same tile across all types avoids rare types winning on a single read.
    # Even if the model is imperfect, selection and effect estimation use disjoint source samples.
    center=(m.sum(axis=1)+.75)/(n.sum(axis=1)+1)
    means=(m+8*center[:,None])/(n+8)
    contrast=(k*means-means.sum(axis=1)[:,None])/(k-1)
    assert (n>=0).all() and (n>=m).all()
    for j,name in enumerate(NAMES):
        eligible=(n[:,j]>=8)&((n.sum(axis=1)-n[:,j])>=50)
        for tag,mask in [('all',eligible),('away',eligible&tiles.away)]:
            for arm,sign in [('low',-1),('high',1)]:
                q=tiles.loc[mask,COLUMNS+['n','block','away']].copy()
                q["score"]=contrast[mask,j]
                q['train_cov']=n[mask,j].astype(int)
                q=q.sort_values(["score","block","start"],ascending=[sign<0,True,True])
                q=q.drop_duplicates('block').head(PER)
                assert len(q)==PER and (q.score*sign>0).all()
                q=q.assign(train=h,target=name,population=tag,arm=arm,order=np.arange(1,len(q)+1))
                yield q

def learn():
    tiles=grid_table()
    for h in [0,1]:
        for name in NAMES:
            tile_counts(tiles,name,h)
            print(h,name,tiles[f"{name}_{h}_n"].median(),flush=True)
    tiles.to_parquet(TILES,compression="zstd",index=False)
    chosen_sites=pd.concat([q for h in [0,1] for q in chosen(tiles,h)],ignore_index=True)
    write(chosen_sites,TAB/'markers.tsv.gz')
    df=[];mats=[]
    ref=get_grid()
    for keyvals,s in chosen_sites.groupby(['train','target','population','arm']):
        mat=windows(ref,key(s.chrom,s.start),key(s.chrom,s.end),expected=s.n.to_numpy())
        tag="_".join(map(str,keyvals))
        a,b=pool(tag,mat)
        df.append(dict(**a,train=keyvals[0],target=keyvals[1],population=keyvals[2],arm=keyvals[3]))
        mats.append(b)
    save_npz(BASE,vstack(mats,format="csr"))
    write(pd.DataFrame(df),TAB/'marker_sets.tsv')
    print("Selection groups",len(df),len(chosen_sites),flush=True)

def project(mode):
    mat=load_npz(BASE)
    groups=read(TAB/'marker_sets.tsv')
    y=lab(mode)
    mu=y.mean(axis=1,dtype=np.float64)
    assert len(groups)==mat.shape[0] and len(groups)==96
    lab_df=genotype_summary(groups,mat@y)
    write(lab_df,TAB/f"lab_markers_{mode}.tsv")
    rows=[]
    for name in CATEGORIES:
        for train in (0,1):
            idx=groups.train.eq(train).values
            rows.append(evaluate(groups.loc[idx],mat[idx],mu,name,1-train))
    refs=pd.concat(rows,ignore_index=True)
    assert np.all(refs.train.astype(int)+refs.half.astype(int)==1)
    print("Held-out median coverage",flush=True)
    print(refs.groupby("type").support.median().round(3).to_string())
    write(refs,TAB/f"reference_markers_{mode}.tsv")
    table=refs[refs.type.isin(NAMES)&(refs.population=="away")].pivot_table(index=['target','arm'],columns="type",values='calibrated')
    print("Held-out contrasts low minus high",flush=True)
    print((table.xs("low",level="arm")-table.xs("high",level="arm")).round(2).to_string())

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument('--stage',choices=['learn','project'],required=True)
    p.add_argument('--mode',choices=['sum','mod'],default="sum")
    args=p.parse_args()
    if args.stage=='learn':learn()
    else:project(args.mode)
