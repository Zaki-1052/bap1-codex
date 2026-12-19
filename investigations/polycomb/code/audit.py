# investigations/polycomb/code/audit.py
"""Reconstruct original contrasts and coordinate definitions before follow-up analyses."""
from helpers import *
from measure import binned_average,get_signal

def main():
    manifest=pd.DataFrame([dict(name=k,path=f,size=f.stat().st_size,sha256=hash_file(f)) for k,f in PATHS.items()])
    write(manifest,TAB/"source_files.tsv")
    pop=[]; comp=[]
    for which,mark in (("me3ac","ac"),("acac","ac"),("atacac","ac"),("dbme3","me3")):
        z=db(which)
        pop.append(dict(source=which,pop="all",**quad(z)))
        z=clean(z[z.chrom.isin(AUTO)]).reset_index(drop=True)
        pop.append(dict(source=which,pop="autosomes",**quad(z)))
        pop.append(dict(source=which,pop="unmasked_autosomes",**quad(z[z.clean])))
        for source in ("normal_"+mark,"P60_"+mark,"epi_"+mark,"epi_"+mark+"_union"):
            y=bed(PATHS[source]); y=y[y.chrom.isin(AUTO)]
            assert (y.end>y.start).all()
            for shift in (0,-1,1):
                q=y.assign(start=y.start+shift)
                a=pd.MultiIndex.from_frame(z[COLUMNS]).isin(pd.MultiIndex.from_frame(q[COLUMNS]))
                comp.append(dict(source=which,compare=source,query=len(z),ref=len(y),bed_start_plus=shift,exact=int(a.sum()),
                           overlap=int(overlap_mask(z,q).sum())))
        if which=="me3ac":
            z["center"]=(z.start+z.end-1)//2
            for gt in ("ctrl","mut"):
                for track in tracknames("me3",gt):
                    sig=np.empty(len(z))
                    for c,i in z.groupby("chrom").indices.items():
                        u=z.iloc[i]
                        sig[i]=binned_average(get_signal(c,track),u.start.to_numpy(),u.end.to_numpy())
                    z[track]=sig
                z[gt]=z[tracknames("me3",gt)].mean(axis=1)
            z["track_fold"]=np.log2((z.mut+0.1)/(z.ctrl+0.1))
            for field1,field2 in [("track_fold","Fold"),("ctrl","Conc_ctrl"),("mut","Conc_mut")]:
                print(field1,field2,st.spearmanr(z[field1],z[field2]).statistic)
            print("same sign significant",int((z[z.FDR<.05].eval("track_fold*Fold")>0).sum()),int((z.FDR<.05).sum()))
            write(z,TAB/"original_me3_ac.tsv.gz",float_format="%.10g")
            for name,ref in (("ub_gain","gain"),("ub_loss","loss"),("ub_other","other")):
                ub=read(OUT/"ub.tsv.gz")
                ub=ub[(ub.direction==ref)&ub.clean&ub.valid_summit]
                overlap=overlap_mask(z,point(ub))
                pop.append(dict(source=which,pop="clean_with_"+name+"_summit",**quad(z[z.clean&overlap])))
    pop=pd.DataFrame(pop)
    comp=pd.DataFrame(comp)
    print(pop.to_string(index=False));print(comp.to_string(index=False))
    write(pop,TAB/"legacy_genotype.tsv")
    write(comp,TAB/"legacy_coordinates.tsv")
    print(read(OUT/"region_sources.tsv").to_string(index=False))
if __name__=="__main__":
    main()
