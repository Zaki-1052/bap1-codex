# investigations/architecture/code/local_boundary.py
"""Local insulation against both flanks, sensitivity to background density."""
from boundary import *
def run():
    d=table()
    rows=[]
    recovered=len(sys.argv)>1 and sys.argv[1]=="reassigned"
    if recovered:
        keys=["chrom","start","end"]
        values=read("recovered_boundaries.tsv.gz").rename(columns={"chromosome":"chrom","start (bp)":"start","end (bp)":"end"})
        d=d[keys].merge(values,on=keys,validate="1:1")
    for mode in ['ice','raw']:
        full=[]
        for c in AUTOS:
            n=LENGTH[c]//25000
            ids=np.arange(16,n-16)
            full.append(pd.DataFrame({'chrom':c,'start':ids*25000,'end':ids*25000+25000}))
        sites=pd.concat(full,ignore_index=True)
        scores=insulation(sites,mode)
        for k in (4,8,16):
            values=scores[['w'+str(k)+'_'+s for s in LIB]]
            # The control crossing windows are upstream and downstream of
            # the central window. They contain the same set of offsets.
            q=values-.5*(values.shift(k+1)+values.shift(-k-1))
            q.loc[sites.chrom.ne(sites.chrom.shift(k+1))|sites.chrom.ne(sites.chrom.shift(-k-1)),:]=np.nan
            f=sites.join(q).dropna().merge(d,on=['chrom','start','end'],validate='1:1')
            y=f[q.columns].to_numpy()
            base=(f.S2+f.S4).to_numpy()/2
            delta=(f.S4-f.S2).to_numpy()
            print(mode,k,len(f),'same stage r',np.mean(z(y[:,:3].mean(1))*z(f.S2.to_numpy())),
                  np.mean(z(y[:,6:9].mean(1))*z(f.S4.to_numpy())))
            for axis,x in [('delta',delta),('mean',base)]:
                tab,_=projections(z(x),y,f.chrom.to_numpy(),boot=True)
                rows.append(tab.assign(axis=axis,mode=mode,k=k))
    t=pd.concat(rows)
    write(t,'boundary_local_reassigned.tsv' if recovered else 'boundary_local.tsv')
    print(t.query("axis=='delta' and mode=='ice'")[['k','contrast','pearson','estimate','lo','hi']].round(5).to_string(index=False))
if __name__=='__main__':run()
