import pyBigWig, numpy as np, sys
p=sys.argv[1]
bw=pyBigWig.open(p)
# unit: min nonzero over chr14 30-33 Mb
iv=bw.intervals("chr14",30000000,33000000)
v=np.array([x for _,_,x in iv]); unit=v[v>0].min()
ratio=v[v>0]/unit
print('unit',unit,'max dev from integer',np.abs(ratio-np.round(ratio)).max())
def s(c,a,b):
    tot=0.0
    for st,en,x in bw.intervals(c,a,b):
        st=max(st,a); en=min(en,b); tot+=x*(en-st)/50.0
    return tot/unit
core=s("chr14",31254032,31256791); fl=s("chr14",31243400,31253400)+s("chr14",31257400,31267400)
print('core units',core,'flank units',fl,'ratio',core/fl)
