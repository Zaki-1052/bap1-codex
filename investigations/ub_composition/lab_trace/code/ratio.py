# research/investigations/ub_composition/lab_trace/code/ratio.py
# Observed rnorm/input ratio per library on chr19 (the last lab run's factor, read from the files).
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pyBigWig, numpy as np
from binarr import bins
for g in ["Ctrl","Mut"]:
    for i in range(1,7):
        a=pyBigWig.open(f"/media/rs_256/normalization/H2AK119ub{g}{i}.bw"); b=pyBigWig.open(f"/media/rs_256/normalization/H2AK119ub{g}{i}_rnorm.bw")
        x=bins(a,"chr19"); y=bins(b,"chr19")
        m=(x>0.5)&np.isfinite(y)
        r=y[m]/x[m]
        big=(x>3)&np.isfinite(y)
        rb=y[big]/x[big]
        print(g,i,"n",m.sum(),"median ratio",round(np.median(r),4),"ratio for x>3 median",round(np.median(rb),4),"IQR",np.round(np.percentile(rb,[5,25,75,95]),4), "corr", round(np.corrcoef(x[m],y[m])[0,1],5), "zero_mismatch", int(((x==0)!=(y==0)).sum()))
